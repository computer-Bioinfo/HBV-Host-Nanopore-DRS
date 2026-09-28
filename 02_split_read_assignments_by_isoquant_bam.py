import os
import shlex
import subprocess
from pathlib import Path
import pandas as pd

# ============================================================
# 0. 参数
# ============================================================

SAMPLE_TABLE = "samples.tsv"

COMMON_ASSIGNMENT = "plc_Mock_vs_HBV.read_assignments.tsv"

OUTDIR = Path("read_assignments_by_isoquant_bam")
READ_ID_DIR = OUTDIR / "isoquant_bam_read_ids"

OUTDIR.mkdir(parents=True, exist_ok=True)
READ_ID_DIR.mkdir(parents=True, exist_ok=True)


# ============================================================
# 1. 工具函数
# ============================================================

def clean_read_id(x):
    x = str(x).strip().split()[0]
    if x.endswith("/1") or x.endswith("/2"):
        x = x[:-2]
    return x


def run_cmd(cmd):
    print(cmd)
    subprocess.run(cmd, shell=True, check=True, executable="/bin/bash")


def detect_header(path):
    candidates = {"read_id", "read", "read_name", "query_name", "qname"}

    with open(path, "r") as f:
        for i, line in enumerate(f):
            line = line.rstrip("\n")
            if not line:
                continue

            fields = line.split("\t")
            clean_fields = [x.lstrip("#") for x in fields]
            lower_fields = [x.lower() for x in clean_fields]

            if any(x in candidates for x in lower_fields):
                return i, clean_fields

    raise ValueError("Cannot detect header line in read_assignments.tsv")


def find_read_col(columns):
    candidates = ["read_id", "read", "read_name", "query_name", "qname"]
    lower_map = {c.lower(): c for c in columns}

    for c in candidates:
        if c in lower_map:
            return lower_map[c]

    raise ValueError(f"Cannot find read_id column. Columns: {columns}")


def find_group_col(columns):
    candidates = [
        "groups",
        "group",
        "sample",
        "file_name",
        "filename",
        "file",
        "dataset",
        "library",
        "barcode",
        "read_group"
    ]

    lower_map = {c.lower(): c for c in columns}

    for c in candidates:
        if c in lower_map:
            return lower_map[c]

    return None


# ============================================================
# 2. 主程序
# ============================================================

def main():
    samples = pd.read_csv(SAMPLE_TABLE, sep="\t")

    required = {"sample", "group", "isoquant_bam", "unfiltered_modbam", "assignment_group"}
    missing = required - set(samples.columns)

    if missing:
        raise ValueError(
            f"{SAMPLE_TABLE} missing columns: {missing}\n"
            f"Required columns: sample, group, isoquant_bam, unfiltered_modbam, assignment_group"
        )

    samples["isoquant_bam"] = samples["isoquant_bam"].astype(str).str.replace("\r", "", regex=False)
    samples["unfiltered_modbam"] = samples["unfiltered_modbam"].astype(str).str.replace("\r", "", regex=False)
    samples["assignment_group"] = samples["assignment_group"].astype(str).str.replace("\r", "", regex=False)

    if not os.path.exists(COMMON_ASSIGNMENT):
        raise FileNotFoundError(COMMON_ASSIGNMENT)

    # 1. 从 IsoQuant 输入 BAM 提取 read_id
    for _, row in samples.iterrows():
        sample = row["sample"]
        bam = row["isoquant_bam"]

        out_id = READ_ID_DIR / f"{sample}.isoquant_bam.read_ids.txt"

        if out_id.exists() and out_id.stat().st_size > 0:
            print(f"[skip existing read_id file] {out_id}")
            continue

        if not os.path.exists(bam):
            raise FileNotFoundError(f"IsoQuant BAM not found: {bam}")

        cmd = (
            f"set -o pipefail; "
            f"samtools view {shlex.quote(bam)} "
            f"| cut -f1 "
            f"| sort -u "
            f"> {shlex.quote(str(out_id))}"
        )

        run_cmd(cmd)
        run_cmd(f"wc -l {shlex.quote(str(out_id))}")

    # 2. 检测 read_assignments 表头
    header_line, columns = detect_header(COMMON_ASSIGNMENT)
    read_col = find_read_col(columns)
    group_col = find_group_col(columns)

    print("Header line:", header_line)
    print("Read column:", read_col)
    print("Group column:", group_col)
    print("Columns:", columns)

    if group_col is None:
        raise ValueError("No groups/sample column found in read_assignments.tsv")

    # 3. read_id + groups 双重拆分
    new_assignment_paths = []

    for _, row in samples.iterrows():
        sample = row["sample"]
        assignment_group = str(row["assignment_group"])

        read_id_file = READ_ID_DIR / f"{sample}.isoquant_bam.read_ids.txt"
        out_file = OUTDIR / f"{sample}.read_assignments.tsv"

        if out_file.exists():
            out_file.unlink()

        print("\n======================================")
        print(f"Splitting assignment for sample: {sample}")
        print(f"assignment_group: {assignment_group}")
        print("======================================")

        with open(read_id_file) as f:
            sample_read_ids = set(clean_read_id(x) for x in f if x.strip())

        print("IsoQuant BAM read IDs:", len(sample_read_ids))

        first_write = True
        total_written = 0
        total_readid_matched = 0
        total_group_matched = 0
        total_both_matched = 0

        reader = pd.read_csv(
            COMMON_ASSIGNMENT,
            sep="\t",
            skiprows=header_line + 1,
            names=columns,
            chunksize=500000,
            dtype=str
        )

        for chunk in reader:
            ids = chunk[read_col].map(clean_read_id)

            readid_keep = ids.isin(sample_read_ids)
            group_keep = chunk[group_col].astype(str) == assignment_group

            keep = readid_keep & group_keep

            total_readid_matched += int(readid_keep.sum())
            total_group_matched += int(group_keep.sum())
            total_both_matched += int(keep.sum())

            if keep.sum() == 0:
                continue

            sub = chunk.loc[keep].copy()

            sub.to_csv(
                out_file,
                sep="\t",
                index=False,
                mode="w" if first_write else "a",
                header=first_write
            )

            first_write = False
            total_written += len(sub)

        print("Rows matched by read_id:", total_readid_matched)
        print("Rows matched by group:", total_group_matched)
        print("Rows matched by both:", total_both_matched)
        print("Written assignments:", total_written)
        print("Output:", out_file)

        if total_written == 0:
            raise RuntimeError(
                f"No assignments written for {sample}. "
                f"Check assignment_group and read_id overlap."
            )

        new_assignment_paths.append(str(out_file))

    # 4. 输出新样本表
    samples2 = samples.copy()
    samples2["read_assignments"] = new_assignment_paths

    samples2.to_csv(
        "samples.with_isoquant_bam_split_assignments.tsv",
        sep="\t",
        index=False
    )

    print("\nDone.")
    print("Generated: samples.with_isoquant_bam_split_assignments.tsv")


if __name__ == "__main__":
    main()
