import subprocess
import shlex
from pathlib import Path
import pandas as pd
import numpy as np

# ============================================================
# 0. 参数
# ============================================================

SAMPLE_TABLE = "samples.isoquant_assignment.count_gt0.tsv"

SUBSET_BAM_DIR = Path(modkit_extract_calls_isoquant_assignment_reads/bam_subset")

OUTDIR = Path("polyA_isoquant_assignment_reads")
OUTDIR.mkdir(parents=True, exist_ok=True)

MAX_VALID_POLYA = 500


# ============================================================
# 1. 从 BAM 里提取 read_id 和 pt:i
# ============================================================

def extract_polyA_from_bam(bam_path, out_tsv):
    """
    从 BAM 中提取 read_id 和 pt:i poly(A) tail length。
    输出列：
    read_id, polyA_length
    """

    cmd = (
        f"samtools view {shlex.quote(str(bam_path))} "
        r"""| awk 'BEGIN{OFS="\t"}{
            pt="NA";
            for(i=12;i<=NF;i++){
                if($i ~ /^pt:i:/){
                    split($i,a,":");
                    pt=a[3];
                }
            }
            print $1, pt;
        }' """
        f"> {shlex.quote(str(out_tsv))}"
    )

    print(cmd)
    subprocess.run(cmd, shell=True, check=True, executable="/bin/bash")


def summarize_polyA(df):
    """
    对 transcript-level poly(A) 进行汇总。
    """

    summary = (
        df.groupby(["sample", "group", "gene_id", "transcript_id"], dropna=False)
        .agg(
            n_reads_with_polyA=("polyA_length", "size"),
            mean_polyA=("polyA_length", "mean"),
            median_polyA=("polyA_length", "median"),
            sd_polyA=("polyA_length", "std"),
            q25_polyA=("polyA_length", lambda x: np.percentile(x, 25)),
            q75_polyA=("polyA_length", lambda x: np.percentile(x, 75)),
            min_polyA=("polyA_length", "min"),
            max_polyA=("polyA_length", "max")
        )
        .reset_index()
    )

    summary["sd_polyA"] = summary["sd_polyA"].fillna(0)

    return summary


# ============================================================
# 2. 主程序
# ============================================================

def main():
    samples = pd.read_csv(SAMPLE_TABLE, sep="\t", dtype=str)

    all_summary = []
    qc_rows = []

    for _, row in samples.iterrows():
        sample = row["sample"]
        group = row["group"]
        assignment_file = row["read_assignments"]

        bam = SUBSET_BAM_DIR / f"{sample}.isoquant_assignment_reads.modtag.primary.bam"

        if not bam.exists():
            raise FileNotFoundError(f"Subset BAM not found: {bam}")

        if not Path(assignment_file).exists():
            raise FileNotFoundError(f"Assignment file not found: {assignment_file}")

        print("\n======================================")
        print("Sample:", sample)
        print("BAM:", bam)
        print("Assignment:", assignment_file)
        print("======================================")

        raw_polyA_tsv = OUTDIR / f"{sample}.read_polyA.raw.tsv"
        clean_polyA_tsv = OUTDIR / f"{sample}.read_polyA.valid.tsv"
        transcript_summary_tsv = OUTDIR / f"{sample}.transcript_polyA_summary.tsv"

        # 1. 从 BAM 提取 read_id + pt:i
        extract_polyA_from_bam(bam, raw_polyA_tsv)

        poly = pd.read_csv(
            raw_polyA_tsv,
            sep="\t",
            names=["read_id", "polyA_length"],
            dtype={"read_id": str, "polyA_length": str}
        )

        n_total_reads = len(poly)
        n_with_pt_tag = int((poly["polyA_length"] != "NA").sum())

        poly["polyA_length"] = pd.to_numeric(poly["polyA_length"], errors="coerce")

        n_pt_minus1 = int((poly["polyA_length"] == -1).sum())
        n_pt_0 = int((poly["polyA_length"] == 0).sum())

        # 2. 主分析保留有效 poly(A)
        poly_valid = poly[
            (poly["polyA_length"] >= MIN_VALID_POLYA) &
            (poly["polyA_length"] <= MAX_VALID_POLYA)
        ].copy()

        n_valid = len(poly_valid)

        poly_valid.to_csv(clean_polyA_tsv, sep="\t", index=False)

        # 3. 读 assignment：read_id -> transcript_id
        assign = pd.read_csv(assignment_file, sep="\t", dtype=str)

        required_cols = {"read_id", "transcript_id"}
        missing = required_cols - set(assign.columns)
        if missing:
            raise ValueError(f"{assignment_file} missing columns: {missing}")

        if "gene_id" not in assign.columns:
            assign["gene_id"] = "NA"

        assign = assign[["read_id", "gene_id", "transcript_id"]].drop_duplicates()

        # 4. 合并 poly(A) 和 transcript assignment
        merged = poly_valid.merge(assign, on="read_id", how="inner")

        merged["sample"] = sample
        merged["group"] = group

        read_level_out = OUTDIR / f"{sample}.read_transcript_polyA.tsv"
        merged.to_csv(read_level_out, sep="\t", index=False)

        # 5. transcript-level 汇总
        summary = summarize_polyA(merged)
        summary.to_csv(transcript_summary_tsv, sep="\t", index=False)

        all_summary.append(summary)

        qc_rows.append({
            "sample": sample,
            "group": group,
            "subset_bam_reads": n_total_reads,
            "reads_with_pt_tag": n_with_pt_tag,
            "reads_pt_minus1": n_pt_minus1,
            "reads_pt_0": n_pt_0,
            "valid_polyA_reads_pt_gt0_le500": n_valid,
            "valid_polyA_fraction_of_subset_bam": n_valid / n_total_reads if n_total_reads > 0 else np.nan,
            "valid_polyA_reads_with_assignment": merged["read_id"].nunique(),
            "transcripts_with_valid_polyA": merged["transcript_id"].nunique()
        })

        print("subset_bam_reads:", n_total_reads)
        print("reads_with_pt_tag:", n_with_pt_tag)
        print("reads_pt_minus1:", n_pt_minus1)
        print("reads_pt_0:", n_pt_0)
        print("valid_polyA_reads:", n_valid)
        print("valid_polyA_reads_with_assignment:", merged["read_id"].nunique())
        print("transcripts_with_valid_polyA:", merged["transcript_id"].nunique())

    # 6. 合并所有样本 summary
    if all_summary:
        all_summary_df = pd.concat(all_summary, ignore_index=True)
    else:
        all_summary_df = pd.DataFrame()

    all_summary_df.to_csv(
        OUTDIR / "all_samples.transcript_polyA_summary.tsv",
        sep="\t",
        index=False
    )

    qc = pd.DataFrame(qc_rows)
    qc.to_csv(
        OUTDIR / "polyA_extraction_qc.tsv",
        sep="\t",
        index=False
    )

    print("\nDone.")
    print("QC:", OUTDIR / "polyA_extraction_qc.tsv")
    print("All transcript summary:", OUTDIR / "all_samples.transcript_polyA_summary.tsv")


if __name__ == "__main__":
    main()
