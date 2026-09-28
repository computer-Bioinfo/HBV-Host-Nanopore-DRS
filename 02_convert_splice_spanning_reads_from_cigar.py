#!/usr/bin/env python3
import re
import pandas as pd
from pathlib import Path

# ======================================================
# 0. 路径
# ======================================================

base_dir1 = Path("/mnt/gxy/host-virus/HIV-CEll/hbv-plc/mock1/AS/")
base_dir2 = Path("/mnt/gxy/host-virus/HIV-CEll/hbv-plc/mock2/AS/")
base_dir3 = Path("/mnt/gxy/host-virus/HIV-CEll/hbv-plc/mock3/AS/")
base_dir4 = Path("/mnt/gxy/host-virus/HIV-CEll/hbv-plc/hbv-241205/AS/")
base_dir5 = Path("/mnt/gxy/host-virus/HIV-CEll/hbv-plc/hbv-241230/AS/")
base_dir6 = Path("/mnt/gxy/host-virus/HIV-CEll/hbv-plc/hbv-250226/AS/")
base_dir7 = Path("/mnt/gxy/host-virus/HIV-CEll/hbv-plc/trans")

# ======================================================
# 1. 每个样本的 CIGAR TSV 文件
# ======================================================
# 文件格式：
# read_id  chrom  start  cigar  mapq
#
# 下面文件名按你的真实文件名修改

sample_files = {
    "Mock1": base_dir1/ "splice_spanning_reads.tsv",
    "Mock2": base_dir2/ "splice_spanning_reads.tsv",
    "Mock3": base_dir3/ "splice_spanning_reads.tsv",
    "HBV241205":  base_dir4/ "splice_spanning_reads.tsv",
    "HBV241230":  base_dir5/ "splice_spanning_reads.tsv",
    "HBV250226":  base_dir6/ "splice_spanning_reads.tsv",
}

out_file = base_dir7 / "02_all_samples.splice_spanning_junctions.tsv"

# ======================================================
# 2. CIGAR 解析函数
# ======================================================

cigar_re = re.compile(r"(\d+)([MIDNSHP=X])")

def parse_cigar_junctions(chrom, start, cigar):
    """
    输入：
      chrom: 染色体
      start: SAM/BAM 1-based leftmost position
      cigar: CIGAR string

    输出：
      每个 N 对应一个 junction：
      junction_start = N 开始的参考基因组坐标
      junction_end   = N 结束的参考基因组坐标

    注意：
      M, D, N, =, X 消耗 reference
      I, S, H, P 不消耗 reference
    """

    if pd.isna(cigar) or cigar == "*" or cigar == "":
        return []

    ref_pos = int(start)
    junctions = []

    for length_str, op in cigar_re.findall(cigar):
        length = int(length_str)

        if op in ["M", "=", "X", "D"]:
            ref_pos += length

        elif op == "N":
            junction_start = ref_pos
            junction_end = ref_pos + length - 1

            junctions.append({
                "chrom": chrom,
                "junction_start": junction_start,
                "junction_end": junction_end,
                "junction_length": length
            })

            ref_pos += length

        elif op in ["I", "S", "H", "P"]:
            # 不消耗 reference
            continue

        else:
            raise ValueError(f"Unknown CIGAR operation: {op}")

    return junctions

# ======================================================
# 3. 逐样本读取并提取 junction
# ======================================================

all_rows = []

for sample, file_path in sample_files.items():

    if not file_path.exists():
        raise FileNotFoundError(f"找不到文件: {file_path}")

    print(f"Reading {sample}: {file_path}")

    df = pd.read_csv(
        file_path,
        sep="\t",
        header=None,
        names=["read_id", "chrom", "start", "cigar", "mapq"],
        dtype={
            "read_id": str,
            "chrom": str,
            "start": int,
            "cigar": str,
            "mapq": float
        }
    )

    print(f"  input reads: {df.shape[0]}")

    n_reads_with_junction = 0
    n_junction_rows = 0

    for _, row in df.iterrows():

        junctions = parse_cigar_junctions(
            chrom=row["chrom"],
            start=row["start"],
            cigar=row["cigar"]
        )

        if len(junctions) > 0:
            n_reads_with_junction += 1

        for j in junctions:
            n_junction_rows += 1

            junction_id = (
                f"{j['chrom']}:{j['junction_start']}-{j['junction_end']}"
            )

            all_rows.append({
                "sample": sample,
                "read_id": row["read_id"],
                "chrom": j["chrom"],
                "junction_start": j["junction_start"],
                "junction_end": j["junction_end"],
                "junction_length": j["junction_length"],
                "junction_id": junction_id,
                "read_start": row["start"],
                "cigar": row["cigar"],
                "mapq": row["mapq"]
            })

    print(f"  reads with junction: {n_reads_with_junction}")
    print(f"  junction rows: {n_junction_rows}")

# ======================================================
# 4. 输出
# ======================================================

out_df = pd.DataFrame(all_rows)

if out_df.empty:
    raise RuntimeError("没有从 CIGAR 中提取到任何 junction，请检查 CIGAR 是否包含 N。")

out_df.to_csv(out_file, sep="\t", index=False)

print("Done.")
print(f"Output: {out_file}")
print(f"Total junction rows: {out_df.shape[0]}")
print("Samples:")
print(out_df["sample"].value_counts())
