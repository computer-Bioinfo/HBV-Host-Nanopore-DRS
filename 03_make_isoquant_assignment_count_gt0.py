import pandas as pd
import numpy as np
from pathlib import Path

# ============================================================
# 0. 参数
# ============================================================

SAMPLE_TABLE = "samples.with_isoquant_bam_split_assignments.tsv"

ISOQUANT_COUNT_FILE = "plc_Mock_vs_HBV.discovered_transcript_grouped_file_name_counts.tsv"

OUTDIR = Path("isoquant_assignment_count_gt0")
OUTDIR.mkdir(parents=True, exist_ok=True)

OUTPUT_SAMPLE_TABLE = "samples.isoquant_assignment.count_gt0.tsv"

CHUNKSIZE = 500000

# IsoQuant 默认 transcript quantification unique_only 对应的 read assignment 类型
ISOQUANT_TYPES = {
    "unique",
    "unique_minor_difference"
}

MIN_ISOQUANT_COUNT = 0


# ============================================================
# 1. 工具函数
# ============================================================

def clean_read_id(x):
    x = str(x).strip().split()[0]
    if x.endswith("/1") or x.endswith("/2"):
        x = x[:-2]
    return x


def valid_id(x):
    x = str(x)
    return x not in {"", ".", "NA", "NaN", "nan", "None", "none", "*"}


def find_col(columns, candidates, required=True):
    clean_cols = [str(c).lstrip("#") for c in columns]
    lower_map = {c.lower(): orig for c, orig in zip(clean_cols, columns)}

    for c in candidates:
        if c.lower() in lower_map:
            return lower_map[c.lower()]

    if required:
        raise ValueError(
            f"Cannot find column from {candidates}\n"
            f"Available columns: {list(columns)}"
        )

    return None


def find_transcript_col_in_count(df):
    candidates = ["transcript_id", "isoform_id", "transcript", "isoform", "target_id"]

    lower_map = {str(c).lower(): c for c in df.columns}

    for c in candidates:
        if c.lower() in lower_map:
            return lower_map[c.lower()]

    # 如果没有明确列名，默认第一列是 transcript_id
    return df.columns[0]


# ============================================================
# 2. 单样本处理
# ============================================================

def process_one_sample(sample, infile, outfile, expressed_txs):
    print("\n======================================")
    print(f"Sample: {sample}")
    print(f"Input assignment: {infile}")
    print(f"Expressed transcripts in IsoQuant count table: {len(expressed_txs)}")
    print(f"Output: {outfile}")
    print("======================================")

    header = pd.read_csv(infile, sep="\t", nrows=0)
    columns = header.columns.tolist()

    read_col = find_col(columns, ["read_id", "read", "read_name", "query_name", "qname"])
    tx_col = find_col(columns, ["isoform_id", "transcript_id", "assigned_transcript", "transcript"])
    gene_col = find_col(columns, ["gene_id", "assigned_gene", "gene"], required=False)
    type_col = find_col(columns, ["assignment_type", "assignment", "assignment_category"])

    print("read_col:", read_col)
    print("tx_col:", tx_col)
    print("gene_col:", gene_col)
    print("type_col:", type_col)

    usecols = [read_col, tx_col, type_col]
    if gene_col is not None:
        usecols.append(gene_col)

    all_rows = []

    total_rows = 0
    unique_like_rows = 0
    count_gt0_rows = 0

    for chunk in pd.read_csv(
        infile,
        sep="\t",
        dtype=str,
        chunksize=CHUNKSIZE,
        usecols=usecols
    ):
        total_rows += len(chunk)

        tmp = pd.DataFrame()
        tmp["read_id"] = chunk[read_col].map(clean_read_id)
        tmp["transcript_id"] = chunk[tx_col].astype(str)
        tmp["assignment_type"] = chunk[type_col].astype(str).str.lower()

        if gene_col is not None:
            tmp["gene_id"] = chunk[gene_col].astype(str)
        else:
            tmp["gene_id"] = "NA"

        # 1. 保留 unique + unique_minor_difference
        keep_type = tmp["assignment_type"].isin(
            {x.lower() for x in ISOQUANT_TYPES}
        )

        tmp = tmp[keep_type].copy()
        unique_like_rows += len(tmp)

        # 2. 有效 ID
        tmp = tmp[tmp["read_id"].map(valid_id)]
        tmp = tmp[tmp["transcript_id"].map(valid_id)]

        # 3. 限制到该样本 IsoQuant count > 0 的 transcript
        tmp = tmp[tmp["transcript_id"].isin(expressed_txs)].copy()
        count_gt0_rows += len(tmp)

        if not tmp.empty:
            all_rows.append(tmp)

    if not all_rows:
        out = pd.DataFrame(columns=["read_id", "gene_id", "transcript_id", "assignment_type"])
        out.to_csv(outfile, sep="\t", index=False)

        return {
            "sample": sample,
            "total_assignment_rows": total_rows,
            "unique_like_rows": unique_like_rows,
            "count_gt0_rows": count_gt0_rows,
            "unique_read_ids_after_filter": 0,
            "reads_removed_multi_transcript": 0,
            "output_rows": 0,
            "output_transcripts": 0
        }

    df = pd.concat(all_rows, ignore_index=True)

    # 去掉完全重复行
    df = df.drop_duplicates(
        subset=["read_id", "gene_id", "transcript_id", "assignment_type"]
    )

    # 4. 确保 one read → one transcript
    n_tx = df.groupby("read_id")["transcript_id"].nunique()

    one_tx_reads = set(n_tx[n_tx == 1].index)
    multi_tx_reads = set(n_tx[n_tx > 1].index)

    out = df[df["read_id"].isin(one_tx_reads)].copy()

    # 同一 read 如果还有重复记录，保留一行
    out = out.drop_duplicates(subset=["read_id"])

    out = out[["read_id", "gene_id", "transcript_id", "assignment_type"]]
    out.to_csv(outfile, sep="\t", index=False)

    stats = {
        "sample": sample,
        "total_assignment_rows": total_rows,
        "unique_like_rows": unique_like_rows,
        "count_gt0_rows": count_gt0_rows,
        "unique_read_ids_after_filter": df["read_id"].nunique(),
        "reads_removed_multi_transcript": len(multi_tx_reads),
        "output_rows": len(out),
        "output_transcripts": out["transcript_id"].nunique()
    }

    for k, v in stats.items():
        print(f"{k}: {v}")

    return stats


# ============================================================
# 3. 主程序
# ============================================================

def main():
    samples = pd.read_csv(SAMPLE_TABLE, sep="\t")

    count_df = pd.read_csv(ISOQUANT_COUNT_FILE, sep="\t")
    count_tx_col = find_transcript_col_in_count(count_df)

    count_df = count_df.rename(columns={count_tx_col: "transcript_id"})
    count_df["transcript_id"] = count_df["transcript_id"].astype(str)

    print("IsoQuant count file:", ISOQUANT_COUNT_FILE)
    print("Transcript column:", count_tx_col)
    print("Count columns:", count_df.columns.tolist())

    stats_all = []
    new_paths = []

    for _, row in samples.iterrows():
        sample = row["sample"]
        infile = row["read_assignments"]

        count_col = SAMPLE_TO_COUNT_COL.get(sample, sample)

        if count_col not in count_df.columns:
            raise ValueError(
                f"Count column {count_col} not found for sample {sample}.\n"
                f"Available columns: {count_df.columns.tolist()}"
            )

        tmp_count = count_df[["transcript_id", count_col]].copy()
        tmp_count[count_col] = pd.to_numeric(tmp_count[count_col], errors="coerce").fillna(0)

        expressed_txs = set(
            tmp_count.loc[tmp_count[count_col] > MIN_ISOQUANT_COUNT, "transcript_id"]
        )

        outfile = OUTDIR / f"{sample}.isoquant_assignment.count_gt0.tsv"

        stats = process_one_sample(
            sample=sample,
            infile=infile,
            outfile=outfile,
            expressed_txs=expressed_txs
        )

        stats_all.append(stats)
        new_paths.append(str(outfile))

    stats_df = pd.DataFrame(stats_all)

    stats_df.to_csv(
        OUTDIR / "isoquant_assignment_count_gt0_stats.tsv",
        sep="\t",
        index=False
    )

    samples2 = samples.copy()
    samples2["read_assignments"] = new_paths

    samples2.to_csv(
        OUTPUT_SAMPLE_TABLE,
        sep="\t",
        index=False
    )

    print("\nDone.")
    print("Output sample table:", OUTPUT_SAMPLE_TABLE)
    print("Stats:", OUTDIR / "isoquant_assignment_count_gt0_stats.tsv")


if __name__ == "__main__":
    main()
