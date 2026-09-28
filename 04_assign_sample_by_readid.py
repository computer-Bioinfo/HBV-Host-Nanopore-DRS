#!/usr/bin/env python3
import pandas as pd
from pathlib import Path

base_dir = Path("/mnt/gxy/host-virus/HIV-CEll/hbv-plc/trans")

junction_file = base_dir / "02_all_samples.splice_spanning_junctions.tsv"
assignment_file = base_dir / "03_isoquant_read_assignments.clean.tsv"

out_file = base_dir / "04_isoquant_read_assignments.with_sample.tsv"

junctions = pd.read_csv(junction_file, sep="\t", dtype=str)
assign = pd.read_csv(assignment_file, sep="\t", dtype=str)

required_junction_cols = {"sample", "read_id"}
required_assign_cols = {"read_id", "transcript_id"}

missing_junction = required_junction_cols - set(junctions.columns)
missing_assign = required_assign_cols - set(assign.columns)

if missing_junction:
    raise ValueError(f"junction 文件缺少列: {missing_junction}")

if missing_assign:
    raise ValueError(f"assignment 文件缺少列: {missing_assign}")

# ======================================================
# 1. 从 02 junction 文件得到 read_id -> sample 映射
# ======================================================

read_sample = junctions[["read_id", "sample"]].drop_duplicates()

# 检查同一个 read_id 是否出现在多个样本
dup = (
    read_sample
    .groupby("read_id")["sample"]
    .nunique()
    .reset_index(name="n_sample")
)

ambiguous_reads = set(dup.loc[dup["n_sample"] > 1, "read_id"])

if len(ambiguous_reads) > 0:
    print(f"Warning: {len(ambiguous_reads)} read_id 出现在多个样本中，将删除这些 ambiguous reads。")
    read_sample = read_sample[~read_sample["read_id"].isin(ambiguous_reads)]

# ======================================================
# 2. 删除 assignment 里原来的 sample 列
#    因为 03 可能写了 sample=ALL，会和 02 的真实 sample 冲突
# ======================================================

if "sample" in assign.columns:
    assign = assign.drop(columns=["sample"])

# ======================================================
# 3. 根据 read_id 重新分配真实 sample
# ======================================================

assign2 = assign.merge(
    read_sample,
    on="read_id",
    how="left"
)

n_total = assign2.shape[0]
n_with_sample = assign2["sample"].notna().sum()
n_without_sample = assign2["sample"].isna().sum()

print(f"Total read assignments: {n_total}")
print(f"Assignments with sample: {n_with_sample}")
print(f"Assignments without sample: {n_without_sample}")

# 只保留能分配到 sample 的 reads
# 这些 reads 才是后面 junction 分析真正需要的 reads
assign2 = assign2[assign2["sample"].notna()].copy()

# sample 放到第一列
cols = ["sample"] + [c for c in assign2.columns if c != "sample"]
assign2 = assign2[cols]

assign2.to_csv(out_file, sep="\t", index=False)

print("Done.")
print(f"Output: {out_file}")
print("Samples:")
print(assign2["sample"].value_counts())
