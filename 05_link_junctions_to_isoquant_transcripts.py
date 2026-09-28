#!/usr/bin/env python3
import pandas as pd
from pathlib import Path

base_dir = Path("/mnt/gxy/host-virus/HIV-CEll/hbv-plc/trans")

tx_chain_file = base_dir / "01_isoquant_transcript_junction_nochain.tsv"
junction_file = base_dir / "02_all_samples.splice_spanning_junctions.tsv"
assignment_file = base_dir / "04_isoquant_read_assignments.with_sample.tsv"

# 为了兼容你后面的 06，输出文件名仍然叫这个
out_read_level = base_dir / "05_isoquant_linked.read_junction_transcript_level.tsv"
out_support = base_dir / "04_isoquant_linked.transcript_junction_support.tsv"

tx_chain = pd.read_csv(tx_chain_file, sep="\t", dtype=str)
junctions = pd.read_csv(junction_file, sep="\t", dtype=str)
assign = pd.read_csv(assignment_file, sep="\t", dtype=str)

required_chain_cols = {
    "transcript_id",
    "gene_id",
    "gene_name",
    "chrom",
    "strand",
    "n_exons",
    "n_junctions",
    "junction_chain"
}

required_junction_cols = {
    "sample",
    "read_id",
    "junction_id"
}

required_assign_cols = {
    "sample",
    "read_id",
    "transcript_id"
}

missing_chain = required_chain_cols - set(tx_chain.columns)
missing_junction = required_junction_cols - set(junctions.columns)
missing_assign = required_assign_cols - set(assign.columns)

if missing_chain:
    raise ValueError(f"01 transcript junction chain 缺少列: {missing_chain}")

if missing_junction:
    raise ValueError(f"02 junction 文件缺少列: {missing_junction}")

if missing_assign:
    raise ValueError(f"04 assignment 文件缺少列: {missing_assign}")

# 保留必要 assignment 列
keep_assign_cols = [c for c in [
    "sample",
    "read_id",
    "gene_id",
    "gene_name",
    "transcript_id",
    "assignment_type",
    "assignment_category"
] if c in assign.columns]

assign2 = assign[keep_assign_cols].copy()

# 如果 assignment 中没有 gene_id/gene_name，后面从 tx_chain 补
if "gene_id" in assign2.columns:
    assign2 = assign2.rename(columns={"gene_id": "assigned_gene_id"})

if "gene_name" in assign2.columns:
    assign2 = assign2.rename(columns={"gene_name": "assigned_gene_name"})

# 每个 read 的 junction 与 read assignment 合并
read_junction_assign = junctions.merge(
    assign2,
    on=["sample", "read_id"],
    how="inner"
)

print(f"Read-junction rows after joining assignment: {read_junction_assign.shape[0]}")

# transcript -> junction_chain 映射
tx_info = tx_chain[[
    "transcript_id",
    "gene_id",
    "gene_name",
    "chrom",
    "strand",
    "n_exons",
    "n_junctions",
    "junction_chain"
]].drop_duplicates()

linked = read_junction_assign.merge(
    tx_info,
    on="transcript_id",
    how="left"
)

# 判断 read junction 是否在该 transcript model 中
def check_status(row):
    jc = row.get("junction_chain", None)
    jid = row.get("junction_id", None)

    if pd.isna(jc) or jc == "NA" or jc == "":
        return "transcript_without_junction_chain"

    chain_set = set(str(jc).split(";"))

    if jid in chain_set:
        return "in_transcript_model"
    else:
        return "not_in_transcript_model"

linked["status"] = linked.apply(check_status, axis=1)

linked.to_csv(out_read_level, sep="\t", index=False)

# 统计 support
support = (
    linked
    .groupby(
        [
            "sample",
            "transcript_id",
            "gene_id",
            "gene_name",
            "junction_id",
            "status"
        ],
        dropna=False
    )
    .agg(
        assigned_read_support=("read_id", "nunique")
    )
    .reset_index()
)

support.to_csv(out_support, sep="\t", index=False)

print("Done.")
print(f"Read-level output: {out_read_level}")
print(f"Support output: {out_support}")
print("Status counts:")
print(support["status"].value_counts())
print("Samples:")
print(support["sample"].value_counts())
