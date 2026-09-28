#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
python3 07_rebuild_corrected_concordant.py \
  --sample-table ../samples.isoquant_assignment.count_gt0.tsv \
  --pileup-dir 18_concordant_modkit/pileup \
  --reference /mnt/gxy/host-virus/HIV-CEll/reference_genome/hg38_hbv.fa \
  --m6a-background /mnt/gxy/host-virus/HIV-CEll/HUOZI/04unmod.m6A_DRACH.5mer_background.tsv \
  --m5c-background /你的真实路径/04unmod.m5C.5mer_background.tsv \
  --psi-background /你的真实路径/04unmod.Psi.5mer_background.tsv \
  --workdir 19_concordant_corrected_work \
  --corrected-dir 05_corrected_alignment_concordant_reads
Rebuild host corrected RNA-modification site tables from alignment-concordant
modkit pileup, while EXACTLY reproducing the user's original correction logic:

1) keep pileup sites with coverage >= 10
2) expand each 1-bp site by 2 nt on both sides
3) bedtools getfasta -s -bedOut against the real reference genome
4) uppercase 5-mer and convert U -> T
5) match UURT background by 5-mer
6) if 5-mer is absent from the UURT background table, use the global UURT
   background = 100 * sum(modified_count) / sum(coverage)
7) corrected = max(percent_modified - background, 0)

No old biological corrected table is required.

Expected modkit bedMethyl columns follow the original awk workflow:
  $1  chrom
  $2  start
  $3  end
  $6  strand
  $10 coverage
  $11 percent_modified
  $12 modified_count
  $13 canonical_count

Expected UURT 5-mer background table follows the original awk workflow:
  col1 fivemer
  col3 coverage
  col4 modified_count
  col5 background_percent
with one header row.
"""

import argparse
import gzip
import shutil
import subprocess
from pathlib import Path


MOD_FILE_TAG = {
    "m6A_DRACH": "m6A_DRACH",
    "m5C": "m5C",
    "Psi": "Psi",
}


def open_text(path, mode="rt"):
    path = str(path)
    if path.endswith(".gz"):
        return gzip.open(path, mode, encoding="utf-8")
    return open(path, mode, encoding="utf-8")


def run_cmd(cmd, stdout_path=None):
    print("RUN:", " ".join(map(str, cmd)))
    if stdout_path is None:
        subprocess.run(cmd, check=True)
    else:
        with open(stdout_path, "w", encoding="utf-8") as out:
            subprocess.run(cmd, check=True, stdout=out)


def parse_sample_table(path):
    """Read a tab-delimited sample table and return sample/group pairs."""
    import csv

    with open(path, "r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if reader.fieldnames is None:
            raise ValueError(f"Empty sample table: {path}")
        fields = [x.strip() for x in reader.fieldnames]
        if "sample" not in fields or "group" not in fields:
            raise ValueError(
                f"{path} must contain columns 'sample' and 'group'. "
                f"Found: {reader.fieldnames}"
            )

        rows = []
        for row in reader:
            sample = str(row.get("sample", "")).strip()
            group = str(row.get("group", "")).strip()
            if sample:
                rows.append((sample, group))

    if not rows:
        raise ValueError(f"No samples found in {path}")
    return rows


def read_background_table(path):
    """
    Reproduce the original awk logic:

      FNR==NR{
        if(FNR>1){
          bg[$1]=$5;
          total_cov+=$3;
          total_mod+=$4;
        }
        next;
      }

    Returns:
      bg_map[fivemer] = background_percent
      global_bg = 100 * total_modified / total_coverage
    """
    bg = {}
    duplicate_conflicts = 0
    total_cov = 0.0
    total_mod = 0.0
    n_rows = 0

    with open_text(path, "rt") as fh:
        for line_no, line in enumerate(fh, start=1):
            line = line.rstrip("\n\r")
            if not line:
                continue
            if line_no == 1:
                # Original workflow explicitly skipped FNR==1.
                continue

            p = line.split("\t")
            if len(p) < 5:
                raise ValueError(
                    f"Background table {path}, line {line_no}: expected >=5 columns, got {len(p)}"
                )

            kmer = p[0].strip().upper().replace("U", "T")
            try:
                cov = float(p[2])
                mod = float(p[3])
                bgpct = float(p[4])
            except ValueError as e:
                raise ValueError(
                    f"Background table {path}, line {line_no}: columns 3/4/5 must be numeric. "
                    f"Row={p[:5]}"
                ) from e

            if kmer in bg and abs(bg[kmer] - bgpct) > 1e-12:
                duplicate_conflicts += 1

            # Same as awk: later duplicate keys overwrite earlier keys.
            bg[kmer] = bgpct
            total_cov += cov
            total_mod += mod
            n_rows += 1

    if n_rows == 0:
        raise ValueError(f"No data rows found in background table: {path}")
    if total_cov <= 0:
        raise ValueError(f"Background total coverage <=0: {path}")

    global_bg = 100.0 * total_mod / total_cov

    print(f"Background: {path}")
    print(f"  rows               : {n_rows:,}")
    print(f"  unique 5-mers      : {len(bg):,}")
    print(f"  total coverage     : {total_cov:.0f}")
    print(f"  total modified     : {total_mod:.0f}")
    print(f"  global background  : {global_bg:.6f}%")
    print(f"  duplicate conflicts: {duplicate_conflicts:,}")

    return bg, global_bg


def extract_cov10_simple(bedmethyl, simple_out, min_coverage):
    """
    Exact analogue of:
      zcat ... | awk '$10 >= 10 {site=...; print site,$1,$2,$3,$6,$10,$11,$12,$13}'

    Output columns, WITHOUT header:
      site chrom start end strand coverage percent_modified modified_count canonical_count
    """
    n_total = 0
    n_kept = 0
    n_bad = 0

    with open_text(bedmethyl, "rt") as inp, open(simple_out, "w", encoding="utf-8") as out:
        for line_no, line in enumerate(inp, start=1):
            if not line.strip() or line.startswith("#"):
                continue
            p = line.rstrip("\n\r").split("\t")
            n_total += 1

            if len(p) < 13:
                n_bad += 1
                continue

            try:
                cov = float(p[9])
                float(p[10])  # percent_modified
                float(p[11])  # modified_count
                float(p[12])  # canonical_count
            except ValueError:
                n_bad += 1
                continue

            if cov < min_coverage:
                continue

            chrom = p[0]
            start = p[1]
            end = p[2]
            strand = p[5]
            site = f"{chrom}:{start}:{end}:{strand}"

            out.write(
                "\t".join([
                    site, chrom, start, end, strand,
                    p[9], p[10], p[11], p[12]
                ]) + "\n"
            )
            n_kept += 1

    return {
        "pileup_rows": n_total,
        "cov10_rows": n_kept,
        "malformed_rows": n_bad,
    }


def make_5mer_bed(simple_file, bed_file):
    """
    Exact analogue of:
      s=$3-2; e=$4+2; if(s<0)s=0; print $2,s,e,$1,0,$5

    Input simple columns:
      1 site 2 chrom 3 start 4 end 5 strand ...
    """
    n = 0
    with open(simple_file, "r", encoding="utf-8") as inp, \
         open(bed_file, "w", encoding="utf-8") as out:
        for line_no, line in enumerate(inp, start=1):
            if not line.strip():
                continue
            p = line.rstrip("\n\r").split("\t")
            if len(p) < 9:
                raise ValueError(f"{simple_file}, line {line_no}: expected 9 columns")

            site, chrom, start_s, end_s, strand = p[:5]
            start = int(start_s)
            end = int(end_s)
            s = start - 2
            e = end + 2
            if s < 0:
                s = 0

            out.write(f"{chrom}\t{s}\t{e}\t{site}\t0\t{strand}\n")
            n += 1
    return n


def run_getfasta(reference, bed_file, bedout_file):
    if shutil.which("bedtools") is None:
        raise RuntimeError("bedtools not found in PATH")

    cmd = [
        "bedtools", "getfasta",
        "-fi", str(reference),
        "-bed", str(bed_file),
        "-s",
        "-bedOut",
    ]
    run_cmd(cmd, stdout_path=bedout_file)


def merge_5mer(simple_file, bedout_file, with5mer_file):
    """
    Equivalent to the original paste + awk step.

    Output, WITHOUT header:
      site chrom start end strand coverage percent_modified modified_count canonical_count fivemer
    """
    n = 0
    n_non5 = 0

    with open(simple_file, "r", encoding="utf-8") as fs, \
         open(bedout_file, "r", encoding="utf-8") as fb, \
         open(with5mer_file, "w", encoding="utf-8") as out:

        while True:
            a = fs.readline()
            b = fb.readline()

            if not a and not b:
                break
            if bool(a) != bool(b):
                raise RuntimeError(
                    f"Line-count mismatch between {simple_file} and {bedout_file}"
                )

            a = a.rstrip("\n\r").split("\t")
            b = b.rstrip("\n\r").split("\t")

            if len(a) < 9:
                raise ValueError(f"Malformed simple row: {a}")
            if len(b) < 7:
                raise ValueError(f"Malformed bedtools bedOut row: {b}")

            # bedOut appends sequence as the last field.
            seq = b[-1].strip().upper().replace("U", "T")
            if len(seq) != 5:
                n_non5 += 1

            out.write("\t".join(a[:9] + [seq]) + "\n")
            n += 1

    return {"with5mer_rows": n, "non_5nt_sequences": n_non5}


def correct_with_background(with5mer_file, corrected_file, sample, group, bg_map, global_bg):
    """
    Exact analogue of original awk correction:
      bgpct=(fivemer in bg ? bg[fivemer] : global_bg)
      corrected=$7-bgpct
      if(corrected<0) corrected=0
    """
    header = [
        "sample", "group", "site", "chrom", "start", "end", "strand",
        "coverage", "percent_modified", "modified_count", "canonical_count",
        "fivemer", "template_bg_percent", "background_corrected_percent"
    ]

    n = 0
    exact = 0
    fallback = 0
    corrected_values = []

    with open(with5mer_file, "r", encoding="utf-8") as inp, \
         open(corrected_file, "w", encoding="utf-8") as out:
        out.write("\t".join(header) + "\n")

        for line_no, line in enumerate(inp, start=1):
            if not line.strip():
                continue
            p = line.rstrip("\n\r").split("\t")
            if len(p) < 10:
                raise ValueError(f"{with5mer_file}, line {line_no}: expected 10 columns")

            site, chrom, start, end, strand = p[0:5]
            coverage = p[5]
            pct_s = p[6]
            modified_count = p[7]
            canonical_count = p[8]
            fivemer = p[9].upper().replace("U", "T")

            pct = float(pct_s)
            if fivemer in bg_map:
                bgpct = float(bg_map[fivemer])
                exact += 1
            else:
                bgpct = float(global_bg)
                fallback += 1

            corrected = pct - bgpct
            if corrected < 0:
                corrected = 0.0

            out.write("\t".join([
                sample, group, site, chrom, start, end, strand,
                coverage, pct_s, modified_count, canonical_count,
                fivemer, f"{bgpct:.10g}", f"{corrected:.10g}"
            ]) + "\n")

            corrected_values.append(corrected)
            n += 1

    median_corr = None
    if corrected_values:
        corrected_values.sort()
        m = len(corrected_values)
        if m % 2:
            median_corr = corrected_values[m // 2]
        else:
            median_corr = (corrected_values[m // 2 - 1] + corrected_values[m // 2]) / 2

    return {
        "corrected_rows": n,
        "exact_5mer_background": exact,
        "global_background_fallback": fallback,
        "fallback_percent": 100.0 * fallback / n if n else 0.0,
        "median_corrected_percent": median_corr,
    }


def write_combined_summary(rows, path):
    import csv
    if not rows:
        return
    fields = list(rows[0].keys())
    with open(path, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        w.writeheader()
        w.writerows(rows)


def main():
    ap = argparse.ArgumentParser(
        description="Rebuild concordant-read corrected host modification tables using the original 5-mer/UURT workflow."
    )
    ap.add_argument("--sample-table", required=True)
    ap.add_argument("--pileup-dir", required=True)
    ap.add_argument("--reference", required=True)
    ap.add_argument("--m6a-background", required=True)
    ap.add_argument("--m5c-background", required=True)
    ap.add_argument("--psi-background", required=True)
    ap.add_argument("--workdir", default="19_concordant_corrected_work")
    ap.add_argument("--corrected-dir", default="05_corrected_alignment_concordant_reads")
    ap.add_argument("--min-coverage", type=float, default=10.0,
                    help="Base-table filter. Default reproduces old workflow: coverage >= 10")
    ap.add_argument(
        "--mods", nargs="+", default=["m6A_DRACH", "m5C", "Psi"],
        choices=["m6A_DRACH", "m5C", "Psi"],
        help="Modifications to process"
    )
    args = ap.parse_args()

    sample_table = Path(args.sample_table)
    pileup_dir = Path(args.pileup_dir)
    reference = Path(args.reference)
    workdir = Path(args.workdir)
    corrected_dir = Path(args.corrected_dir)

    for p in [sample_table, reference]:
        if not p.exists():
            raise FileNotFoundError(p)

    backgrounds = {
        "m6A_DRACH": Path(args.m6a_background),
        "m5C": Path(args.m5c_background),
        "Psi": Path(args.psi_background),
    }
    for mod in args.mods:
        if not backgrounds[mod].exists():
            raise FileNotFoundError(backgrounds[mod])

    d_simple = workdir / "01_simple"
    d_region = workdir / "02_5mer_region"
    d_seq = workdir / "03_5mer_seq"
    d_with = workdir / "04_with_5mer"
    d_qc = workdir / "06_qc"
    for d in [d_simple, d_region, d_seq, d_with, d_qc, corrected_dir]:
        d.mkdir(parents=True, exist_ok=True)

    samples = parse_sample_table(sample_table)

    # Read each UURT background once.
    bg_cache = {}
    for mod in args.mods:
        print("\n" + "=" * 80)
        print("LOAD UURT BACKGROUND:", mod)
        print("=" * 80)
        bg_cache[mod] = read_background_table(backgrounds[mod])

    summary_rows = []

    for sample, group in samples:
        for mod in args.mods:
            print("\n" + "=" * 80)
            print(f"PROCESS {sample} | {group} | {mod}")
            print("=" * 80)

            tag = MOD_FILE_TAG[mod]
            bedmethyl = pileup_dir / f"{sample}.{tag}.bedmethyl.gz"
            if not bedmethyl.exists():
                # Also allow uncompressed bedMethyl.
                alt = pileup_dir / f"{sample}.{tag}.bedmethyl"
                if alt.exists():
                    bedmethyl = alt
                else:
                    raise FileNotFoundError(bedmethyl)

            simple = d_simple / f"{sample}.{tag}.cov10.simple.tsv"
            region = d_region / f"{sample}.{tag}.5mer_region.bed"
            bedout = d_seq / f"{sample}.{tag}.5mer.bedout"
            with5 = d_with / f"{sample}.{tag}.with_5mer.tsv"
            corrected = corrected_dir / f"{sample}.{tag}.5mer_corrected.tsv"

            s1 = extract_cov10_simple(
                bedmethyl=bedmethyl,
                simple_out=simple,
                min_coverage=args.min_coverage,
            )

            n_bed = make_5mer_bed(simple, region)
            if n_bed != s1["cov10_rows"]:
                raise RuntimeError(
                    f"{sample} {mod}: simple rows ({s1['cov10_rows']}) != BED rows ({n_bed})"
                )

            run_getfasta(reference, region, bedout)

            s2 = merge_5mer(simple, bedout, with5)
            if s2["with5mer_rows"] != s1["cov10_rows"]:
                raise RuntimeError(
                    f"{sample} {mod}: cov10 rows ({s1['cov10_rows']}) != with5mer rows ({s2['with5mer_rows']})"
                )

            bg_map, global_bg = bg_cache[mod]
            s3 = correct_with_background(
                with5mer_file=with5,
                corrected_file=corrected,
                sample=sample,
                group=group,
                bg_map=bg_map,
                global_bg=global_bg,
            )

            if s3["corrected_rows"] != s1["cov10_rows"]:
                raise RuntimeError(
                    f"{sample} {mod}: cov10 rows ({s1['cov10_rows']}) != corrected rows ({s3['corrected_rows']})"
                )

            row = {
                "sample": sample,
                "group": group,
                "modification": mod,
                "pileup_rows": s1["pileup_rows"],
                "coverage_ge_10_rows": s1["cov10_rows"],
                "malformed_pileup_rows": s1["malformed_rows"],
                "non_5nt_sequences": s2["non_5nt_sequences"],
                "exact_5mer_background": s3["exact_5mer_background"],
                "global_background_fallback": s3["global_background_fallback"],
                "fallback_percent": f"{s3['fallback_percent']:.6f}",
                "global_background_percent": f"{global_bg:.10g}",
                "median_corrected_percent": (
                    "NA" if s3["median_corrected_percent"] is None
                    else f"{s3['median_corrected_percent']:.10g}"
                ),
                "corrected_file": str(corrected),
            }
            summary_rows.append(row)

            qc_file = d_qc / f"{sample}.{tag}.qc.tsv"
            write_combined_summary([row], qc_file)

            print(f"  pileup rows              : {s1['pileup_rows']:,}")
            print(f"  coverage >= {args.min_coverage:g} rows : {s1['cov10_rows']:,}")
            print(f"  malformed pileup rows    : {s1['malformed_rows']:,}")
            print(f"  non-5nt fasta sequences  : {s2['non_5nt_sequences']:,}")
            print(f"  exact 5-mer background   : {s3['exact_5mer_background']:,}")
            print(f"  global-bg fallback       : {s3['global_background_fallback']:,} ({s3['fallback_percent']:.4f}%)")
            print(f"  corrected output         : {corrected}")

    summary_file = workdir / "ALL_SAMPLES.corrected_rebuild_summary.tsv"
    write_combined_summary(summary_rows, summary_file)

    print("\n" + "=" * 80)
    print("DONE")
    print("=" * 80)
    print("Final corrected tables:", corrected_dir)
    print("Combined QC summary   :", summary_file)


if __name__ == "__main__":
    main()
