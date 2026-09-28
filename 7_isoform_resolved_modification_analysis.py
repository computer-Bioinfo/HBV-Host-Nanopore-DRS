import os
from pathlib import Path

import numpy as np
import pandas as pd


# ============================================================
# 0. PARAMETERS
# ============================================================

SAMPLE_TABLE = "samples.isoquant_assignment.count_gt0.tsv"

MODKIT_CALL_DIR = Path(
    "concordant_modkit/extract_calls"
)

OUTDIR = Path(
    "concordant_isoform_resolved_modification"
)

CORRECTED_FILES = {
    "m6A_DRACH": {
        "Mock1": "05_corrected_alignment_concordant_reads/Mock1.m6A_DRACH.5mer_corrected.tsv",
        "Mock2": "05_corrected_alignment_concordant_reads/Mock2.m6A_DRACH.5mer_corrected.tsv",
        "Mock3": "05_corrected_alignment_concordant_reads/Mock3.m6A_DRACH.5mer_corrected.tsv",
        "HBV1":  "05_corrected_alignment_concordant_reads/HBV1.m6A_DRACH.5mer_corrected.tsv",
        "HBV2":  "05_corrected_alignment_concordant_reads/HBV2.m6A_DRACH.5mer_corrected.tsv",
        "HBV3":  "05_corrected_alignment_concordant_reads/HBV3.m6A_DRACH.5mer_corrected.tsv",
    },
    "m5C": {
        "Mock1": "05_corrected_alignment_concordant_reads/Mock1.m5C.5mer_corrected.tsv",
        "Mock2": "05_corrected_alignment_concordant_reads/Mock2.m5C.5mer_corrected.tsv",
        "Mock3": "05_corrected_alignment_concordant_reads/Mock3.m5C.5mer_corrected.tsv",
        "HBV1":  "05_corrected_alignment_concordant_reads/HBV1.m5C.5mer_corrected.tsv",
        "HBV2":  "05_corrected_alignment_concordant_reads/HBV2.m5C.5mer_corrected.tsv",
        "HBV3":  "05_corrected_alignment_concordant_reads/HBV3.m5C.5mer_corrected.tsv",
    },
    "Psi": {
        "Mock1": "05_corrected_alignment_concordant_reads/Mock1.Psi.5mer_corrected.tsv",
        "Mock2": "05_corrected_alignment_concordant_reads/Mock2.Psi.5mer_corrected.tsv",
        "Mock3": "05_corrected_alignment_concordant_reads/Mock3.Psi.5mer_corrected.tsv",
        "HBV1":  "05_corrected_alignment_concordant_reads/HBV1.Psi.5mer_corrected.tsv",
        "HBV2":  "05_corrected_alignment_concordant_reads/HBV2.Psi.5mer_corrected.tsv",
        "HBV3":  "05_corrected_alignment_concordant_reads/HBV3.Psi.5mer_corrected.tsv",
    },
}

MOD_CONFIG = {
    "m6A_DRACH": {
        "modified_codes": {"a"},
        "target_base": "A",
    },
    "m5C": {
        "modified_codes": {"m"},
        "target_base": "C",
    },
    "Psi": {
        "modified_codes": {"17802"},
        "target_base": "T",
    },
}

CANONICAL_CODES = {"-"}

MIN_SITE_COVERAGE_FOR_UNION = 10

ALLOWED_ASSIGNMENT_TYPES = {
    "unique",
    "unique_minor_difference",
}

CHUNKSIZE = 1_000_000


# ============================================================
# 1. HELPERS
# ============================================================

def clean_read_id(x):
    if pd.isna(x):
        return None
    x = str(x).strip().split()[0]
    if x.endswith("/1") or x.endswith("/2"):
        x = x[:-2]
    return x


def normalize_strand(x):
    if pd.isna(x):
        return None
    x = str(x).strip()
    if x in {"+", "plus", "forward", "fwd"}:
        return "+"
    if x in {"-", "minus", "reverse", "rev"}:
        return "-"
    return x


def find_col(columns, candidates, required=True):
    clean_cols = [str(c).lstrip("#") for c in columns]
    lower_map = {
        c.lower(): orig
        for c, orig in zip(clean_cols, columns)
    }

    for cand in candidates:
        if cand.lower() in lower_map:
            return lower_map[cand.lower()]

    if required:
        raise ValueError(
            f"Cannot find any of columns {candidates}\n"
            f"Available columns: {list(columns)}"
        )
    return None


def safe_percent(numer, denom):
    numer = pd.to_numeric(numer, errors="coerce")
    denom = pd.to_numeric(denom, errors="coerce")
    return np.where(
        denom > 0,
        100.0 * numer / denom,
        np.nan,
    )


# ============================================================
# 2. SAMPLE TABLE
# ============================================================

def read_sample_table(path):
    df = pd.read_csv(
        path,
        sep="\t",
        dtype=str,
    )

    required = {
        "sample",
        "group",
        "read_assignments",
    }

    missing = required - set(df.columns)

    if missing:
        raise ValueError(
            f"{path} missing columns: {sorted(missing)}"
        )

    df["sample"] = df["sample"].astype(str).str.strip()
    df["group"] = df["group"].astype(str).str.strip()
    df["read_assignments"] = (
        df["read_assignments"]
        .astype(str)
        .str.replace("\r", "", regex=False)
        .str.strip()
    )

    if df["sample"].duplicated().any():
        dup = df.loc[
            df["sample"].duplicated(keep=False),
            "sample"
        ].tolist()
        raise RuntimeError(
            f"Duplicate sample names in {path}: {dup}"
        )

    return df


# ============================================================
# 3. CORRECTED HOST SITE TABLE
# ============================================================

def read_corrected_table(path):
    path = Path(path)

    if not path.exists():
        raise FileNotFoundError(path)

    first = (
        open(path, "r", encoding="utf-8")
        .readline()
        .strip()
        .split("\t")
    )

    if "sample" in first and "site" in first:
        df = pd.read_csv(
            path,
            sep="\t",
            low_memory=False,
        )
    else:
        df = pd.read_csv(
            path,
            sep="\t",
            header=None,
            low_memory=False,
        )

        if df.shape[1] == 12:
            df.columns = [
                "site",
                "chrom",
                "start",
                "end",
                "strand",
                "coverage",
                "percent_modified",
                "modified_count",
                "canonical_count",
                "fivemer",
                "template_bg_percent",
                "background_corrected_percent",
            ]
        elif df.shape[1] == 14:
            df.columns = [
                "sample",
                "group",
                "site",
                "chrom",
                "start",
                "end",
                "strand",
                "coverage",
                "percent_modified",
                "modified_count",
                "canonical_count",
                "fivemer",
                "template_bg_percent",
                "background_corrected_percent",
            ]
        else:
            raise ValueError(
                f"Unexpected column number {df.shape[1]} in {path}"
            )

    required = {
        "chrom",
        "start",
        "end",
        "strand",
        "coverage",
        "percent_modified",
        "modified_count",
        "canonical_count",
        "fivemer",
        "template_bg_percent",
        "background_corrected_percent",
    }

    missing = required - set(df.columns)

    if missing:
        raise ValueError(
            f"{path} missing columns: {sorted(missing)}"
        )

    for col in [
        "start",
        "end",
        "coverage",
        "percent_modified",
        "modified_count",
        "canonical_count",
        "template_bg_percent",
        "background_corrected_percent",
    ]:
        df[col] = pd.to_numeric(
            df[col],
            errors="coerce",
        )

    df = df.dropna(
        subset=[
            "chrom",
            "start",
            "end",
            "strand",
            "coverage",
            "fivemer",
            "template_bg_percent",
        ]
    ).copy()

    df["start"] = df["start"].astype("int64")
    df["end"] = df["end"].astype("int64")
    df["strand"] = df["strand"].map(normalize_strand)
    df["fivemer"] = (
        df["fivemer"]
        .astype(str)
        .str.upper()
        .str.replace("U", "T", regex=False)
    )

    df["site"] = (
        df["chrom"].astype(str)
        + ":"
        + df["start"].astype(str)
        + ":"
        + df["end"].astype(str)
        + ":"
        + df["strand"].astype(str)
    )

    return df


# ============================================================
# 4. CANDIDATE SITE UNION
# ============================================================

def build_candidate_sites(mod_name, sample_names):
    all_sites = []

    for sample in sample_names:
        if sample not in CORRECTED_FILES[mod_name]:
            raise KeyError(
                f"{mod_name}: sample {sample} missing from CORRECTED_FILES"
            )

        f = CORRECTED_FILES[mod_name][sample]
        df = read_corrected_table(f)

        df = df[
            df["coverage"] >= MIN_SITE_COVERAGE_FOR_UNION
        ].copy()

        tmp = df[
            [
                "site",
                "chrom",
                "start",
                "end",
                "strand",
                "fivemer",
                "template_bg_percent",
            ]
        ].drop_duplicates()

        tmp["source_sample"] = sample
        all_sites.append(tmp)

    if not all_sites:
        raise RuntimeError(
            f"{mod_name}: no corrected site tables loaded"
        )

    x = pd.concat(
        all_sites,
        ignore_index=True,
    )

    qc = (
        x.groupby(
            ["site", "chrom", "start", "end", "strand"],
            dropna=False,
        )
        .agg(
            n_fivemer=("fivemer", "nunique"),
            n_background=("template_bg_percent", "nunique"),
        )
        .reset_index()
    )

    bad = qc[
        (qc["n_fivemer"] > 1)
        | (qc["n_background"] > 1)
    ].copy()

    if len(bad) > 0:
        bad_file = (
            OUTDIR
            / mod_name
            / f"{mod_name}.candidate_site_metadata_conflicts.tsv"
        )
        bad_file.parent.mkdir(
            parents=True,
            exist_ok=True,
        )
        bad.to_csv(
            bad_file,
            sep="\t",
            index=False,
        )

        raise RuntimeError(
            f"{mod_name}: {len(bad)} genomic sites have conflicting "
            "fivemer/background across corrected tables.\n"
            f"See: {bad_file}"
        )

    site_info = (
        x.groupby(
            ["site", "chrom", "start", "end", "strand"],
            as_index=False,
            dropna=False,
        )
        .agg(
            fivemer=("fivemer", "first"),
            template_bg_percent=("template_bg_percent", "first"),
            n_samples_in_corrected_union=("source_sample", "nunique"),
        )
    )

    return site_info


# ============================================================
# 5. ISOQUANT ASSIGNMENT
# ============================================================

def read_assignment(path):
    path = Path(path)

    if not path.exists():
        raise FileNotFoundError(path)

    df = pd.read_csv(
        path,
        sep="\t",
        dtype=str,
        low_memory=False,
    )

    read_col = find_col(
        df.columns,
        ["read_id"],
    )
    gene_col = find_col(
        df.columns,
        ["gene_id"],
        required=False,
    )
    tx_col = find_col(
        df.columns,
        ["transcript_id"],
    )
    type_col = find_col(
        df.columns,
        ["assignment_type"],
        required=False,
    )

    out = pd.DataFrame({
        "read_id": df[read_col].map(clean_read_id),
        "transcript_id": df[tx_col].astype(str).str.strip(),
    })

    if gene_col is not None:
        out["gene_id"] = (
            df[gene_col]
            .astype(str)
            .str.strip()
        )
    else:
        out["gene_id"] = "NA"

    if type_col is not None:
        out["assignment_type"] = (
            df[type_col]
            .astype(str)
            .str.strip()
        )

        observed_types = set(
            out["assignment_type"].dropna().unique()
        )

        out = out[
            out["assignment_type"].isin(
                ALLOWED_ASSIGNMENT_TYPES
            )
        ].copy()
    else:
        observed_types = set()

    out = out.dropna(
        subset=[
            "read_id",
            "transcript_id",
        ]
    ).copy()

    n_tx_per_read = (
        out.groupby("read_id")["transcript_id"]
        .nunique()
    )

    bad_tx = n_tx_per_read[
        n_tx_per_read > 1
    ]

    if len(bad_tx) > 0:
        examples = (
            out[
                out["read_id"].isin(
                    bad_tx.index[:20]
                )
            ][
                [
                    "read_id",
                    "gene_id",
                    "transcript_id",
                ]
            ]
            .sort_values(
                [
                    "read_id",
                    "transcript_id",
                ]
            )
        )

        raise RuntimeError(
            f"{path}: {len(bad_tx)} reads map to >1 transcript.\n"
            "Upstream assignment is not one-read -> one-transcript.\n"
            f"Examples:\n{examples.to_string(index=False)}"
        )

    n_gene_per_read = (
        out.groupby("read_id")["gene_id"]
        .nunique()
    )

    bad_gene = n_gene_per_read[
        n_gene_per_read > 1
    ]

    if len(bad_gene) > 0:
        raise RuntimeError(
            f"{path}: {len(bad_gene)} reads map to >1 gene_id"
        )

    out = (
        out.sort_values(
            [
                "read_id",
                "transcript_id",
            ]
        )
        .drop_duplicates(
            subset=["read_id"],
            keep="first",
        )
        .reset_index(drop=True)
    )

    return out, observed_types


# ============================================================
# 6. MODKIT EXTRACT COLUMN DISCOVERY
# ============================================================

def inspect_modkit_columns(path):
    df = pd.read_csv(
        path,
        sep="\t",
        nrows=5,
    )

    cols = df.columns.tolist()

    read_col = find_col(
        cols,
        [
            "read_id",
            "read",
            "read_name",
            "query_name",
            "qname",
        ],
    )

    chrom_col = find_col(
        cols,
        [
            "chrom",
            "ref_name",
            "reference_name",
            "contig",
            "reference",
        ],
    )

    pos_col = find_col(
        cols,
        [
            "ref_position",
            "reference_position",
            "ref_pos",
            "position",
            "pos",
        ],
    )

    call_col = find_col(
        cols,
        [
            "call_code",
            "mod_code",
            "code",
        ],
    )

    strand_col = find_col(
        cols,
        [
            "ref_mod_strand",
            "mod_strand",
            "ref_strand",
            "strand",
        ],
        required=False,
    )

    return {
        "read_col": read_col,
        "chrom_col": chrom_col,
        "pos_col": pos_col,
        "call_col": call_col,
        "strand_col": strand_col,
    }


# ============================================================
# 7. SITE KEY / COORDINATE MODE
# ============================================================

def make_site_key(chrom, pos, strand, mode):
    pos = pd.to_numeric(
        pos,
        errors="coerce",
    ).astype("Int64")

    if mode == "zero_based":
        start = pos
        end = pos + 1

    elif mode == "one_based":
        start = pos - 1
        end = pos

    else:
        raise ValueError(
            f"Unknown coordinate mode: {mode}"
        )

    return (
        chrom.astype(str)
        + ":"
        + start.astype(str)
        + ":"
        + end.astype(str)
        + ":"
        + strand.astype(str)
    )


def choose_coordinate_mode(
    modcall_path,
    colmap,
    candidate_set,
):
    test = pd.read_csv(
        modcall_path,
        sep="\t",
        nrows=200_000,
        low_memory=False,
    )

    chrom = test[
        colmap["chrom_col"]
    ].astype(str)

    pos = test[
        colmap["pos_col"]
    ]

    if colmap["strand_col"] is not None:
        strand = test[
            colmap["strand_col"]
        ].map(normalize_strand)
    else:
        raise RuntimeError(
            f"{modcall_path}: no strand column found in modkit extract calls. "
            "For transcript-resolved modification analysis, strand must not be guessed."
        )

    key0 = make_site_key(
        chrom,
        pos,
        strand,
        "zero_based",
    )

    key1 = make_site_key(
        chrom,
        pos,
        strand,
        "one_based",
    )

    n0 = int(
        key0.isin(candidate_set).sum()
    )

    n1 = int(
        key1.isin(candidate_set).sum()
    )

    if max(n0, n1) == 0:
        raise RuntimeError(
            f"{modcall_path}: neither zero-based nor one-based interpretation "
            "matches any corrected candidate site."
        )

    if n0 == n1:
        raise RuntimeError(
            f"{modcall_path}: coordinate mode ambiguous; "
            f"zero_based={n0}, one_based={n1}"
        )

    if n0 > n1:
        return "zero_based", n0, n1

    return "one_based", n0, n1


# ============================================================
# 8. ONE SAMPLE x ONE MODIFICATION
# ============================================================

def process_one_sample_one_mod(
    sample,
    group,
    mod_name,
    modcall_path,
    assignment_path,
    site_info,
    outdir,
):
    print()
    print("=" * 80)
    print(
        f"Processing {sample} | {mod_name}"
    )
    print("=" * 80)

    modified_codes = MOD_CONFIG[
        mod_name
    ]["modified_codes"]

    candidate_set = set(
        site_info["site"].astype(str)
    )

    assignment, observed_assignment_types = (
        read_assignment(
            assignment_path
        )
    )

    print(
        "Assigned one-read/one-transcript reads:",
        f"{len(assignment):,}",
    )

    if observed_assignment_types:
        print(
            "Assignment types observed before re-check:",
            sorted(observed_assignment_types),
        )

    colmap = inspect_modkit_columns(
        modcall_path
    )

    print(
        "modkit columns:",
        colmap,
    )

    (
        coordinate_mode,
        n0,
        n1,
    ) = choose_coordinate_mode(
        modcall_path,
        colmap,
        candidate_set,
    )

    print(
        f"Coordinate mode: {coordinate_mode}; "
        f"zero_based matches={n0:,}, "
        f"one_based matches={n1:,}"
    )

    partial = []

    n_modkit_rows = 0
    n_candidate_rows = 0
    n_target_or_canonical_rows = 0
    n_rows_after_assignment_merge = 0

    observed_call_codes = {}

    for chunk in pd.read_csv(
        modcall_path,
        sep="\t",
        chunksize=CHUNKSIZE,
        low_memory=False,
    ):
        n_modkit_rows += len(chunk)

        read_id = chunk[
            colmap["read_col"]
        ].map(clean_read_id)

        chrom = chunk[
            colmap["chrom_col"]
        ].astype(str)

        pos = chunk[
            colmap["pos_col"]
        ]

        strand = chunk[
            colmap["strand_col"]
        ].map(normalize_strand)

        site = make_site_key(
            chrom,
            pos,
            strand,
            coordinate_mode,
        )

        call_code = (
            chunk[
                colmap["call_col"]
            ]
            .astype(str)
            .str.strip()
        )

        for k, v in call_code.value_counts().items():
            observed_call_codes[k] = (
                observed_call_codes.get(k, 0)
                + int(v)
            )

        is_candidate_site = site.isin(
            candidate_set
        )

        is_modified = call_code.isin(
            modified_codes
        )

        is_canonical = call_code.isin(
            CANONICAL_CODES
        )

        n_candidate_rows += int(
            is_candidate_site.sum()
        )

        keep = (
            is_candidate_site
            & (
                is_modified
                | is_canonical
            )
        )

        n_target_or_canonical_rows += int(
            keep.sum()
        )

        if keep.sum() == 0:
            continue

        tmp = pd.DataFrame({
            "read_id": read_id[keep].values,
            "site": site[keep].values,
            "modified": (
                is_modified[keep]
                .astype("int8")
                .values
            ),
        })

        tmp = tmp.merge(
            assignment[
                [
                    "read_id",
                    "gene_id",
                    "transcript_id",
                ]
            ],
            on="read_id",
            how="inner",
            validate="many_to_one",
        )

        n_rows_after_assignment_merge += len(
            tmp
        )

        if tmp.empty:
            continue

        tmp["sample"] = sample
        tmp["group"] = group

        g = (
            tmp.groupby(
                [
                    "sample",
                    "group",
                    "gene_id",
                    "transcript_id",
                    "site",
                ],
                as_index=False,
                dropna=False,
            )
            .agg(
                coverage=(
                    "modified",
                    "size",
                ),
                modified_count=(
                    "modified",
                    "sum",
                ),
            )
        )

        partial.append(g)

    if len(partial) == 0:
        print(
            f"WARNING: no matched calls for "
            f"{sample} {mod_name}"
        )

        return (
            pd.DataFrame(),
            {
                "sample": sample,
                "group": group,
                "modification": mod_name,
                "assignment_reads": len(assignment),
                "candidate_sites_union": len(candidate_set),
                "modkit_rows_scanned": n_modkit_rows,
                "candidate_site_call_rows": n_candidate_rows,
                "target_or_canonical_rows": n_target_or_canonical_rows,
                "rows_after_assignment_merge": n_rows_after_assignment_merge,
                "transcript_site_rows": 0,
                "unique_transcripts": 0,
                "unique_genes": 0,
                "coordinate_mode": coordinate_mode,
                "zero_based_matches_test": n0,
                "one_based_matches_test": n1,
                "observed_call_codes": ";".join(
                    f"{k}:{v}"
                    for k, v in sorted(
                        observed_call_codes.items()
                    )
                ),
            },
        )

    result = pd.concat(
        partial,
        ignore_index=True,
    )

    result = (
        result.groupby(
            [
                "sample",
                "group",
                "gene_id",
                "transcript_id",
                "site",
            ],
            as_index=False,
            dropna=False,
        )
        .agg(
            coverage=(
                "coverage",
                "sum",
            ),
            modified_count=(
                "modified_count",
                "sum",
            ),
        )
    )

    result["coverage"] = pd.to_numeric(
        result["coverage"],
        errors="coerce",
    )

    result["modified_count"] = pd.to_numeric(
        result["modified_count"],
        errors="coerce",
    )

    result["canonical_count"] = (
        result["coverage"]
        - result["modified_count"]
    )

    result["percent_modified"] = safe_percent(
        result["modified_count"],
        result["coverage"],
    )

    result = result.merge(
        site_info[
            [
                "site",
                "chrom",
                "start",
                "end",
                "strand",
                "fivemer",
                "template_bg_percent",
                "n_samples_in_corrected_union",
            ]
        ],
        on="site",
        how="left",
        validate="many_to_one",
    )

    if result[
        "template_bg_percent"
    ].isna().any():
        bad = result[
            result[
                "template_bg_percent"
            ].isna()
        ].copy()

        bad_file = (
            outdir
            / f"{sample}.{mod_name}.missing_site_metadata.tsv"
        )

        bad.to_csv(
            bad_file,
            sep="\t",
            index=False,
        )

        raise RuntimeError(
            f"{sample} {mod_name}: "
            f"{len(bad)} transcript-site rows are missing "
            f"corrected-site metadata. See {bad_file}"
        )

    result[
        "background_corrected_percent"
    ] = (
        result["percent_modified"]
        - result["template_bg_percent"]
    ).clip(lower=0)

    out = (
        outdir
        / f"{sample}.{mod_name}.transcript_site_counts.tsv"
    )

    result.to_csv(
        out,
        sep="\t",
        index=False,
    )

    qc = {
        "sample": sample,
        "group": group,
        "modification": mod_name,
        "assignment_reads": len(assignment),
        "candidate_sites_union": len(candidate_set),
        "modkit_rows_scanned": n_modkit_rows,
        "candidate_site_call_rows": n_candidate_rows,
        "target_or_canonical_rows": n_target_or_canonical_rows,
        "rows_after_assignment_merge": n_rows_after_assignment_merge,
        "transcript_site_rows": len(result),
        "unique_transcripts": result[
            "transcript_id"
        ].nunique(),
        "unique_genes": result[
            "gene_id"
        ].nunique(),
        "coordinate_mode": coordinate_mode,
        "zero_based_matches_test": n0,
        "one_based_matches_test": n1,
        "observed_call_codes": ";".join(
            f"{k}:{v}"
            for k, v in sorted(
                observed_call_codes.items()
            )
        ),
    }

    print(
        "Transcript-site rows:",
        f"{len(result):,}",
    )

    print(
        "Transcripts:",
        f"{result['transcript_id'].nunique():,}",
    )

    print(
        "Genes:",
        f"{result['gene_id'].nunique():,}",
    )

    return result, qc


# ============================================================
# 9. GENE-POOLED COUNTS AT THE SAME GENOMIC SITE
# ============================================================

def make_gene_site_counts(
    transcript_site_df,
):
    """
    Pool only:
      same sample
      same group
      same gene
      SAME genomic site

    Do NOT pool all sites of a gene together here.
    """

    df = transcript_site_df.copy()

    for col in [
        "coverage",
        "modified_count",
        "template_bg_percent",
    ]:
        df[col] = pd.to_numeric(
            df[col],
            errors="coerce",
        )

    meta_qc = (
        df.groupby(
            [
                "sample",
                "group",
                "gene_id",
                "site",
            ],
            dropna=False,
        )
        .agg(
            n_chrom=("chrom", "nunique"),
            n_start=("start", "nunique"),
            n_end=("end", "nunique"),
            n_strand=("strand", "nunique"),
            n_fivemer=("fivemer", "nunique"),
            n_background=(
                "template_bg_percent",
                "nunique",
            ),
        )
        .reset_index()
    )

    bad = meta_qc[
        (meta_qc["n_chrom"] > 1)
        | (meta_qc["n_start"] > 1)
        | (meta_qc["n_end"] > 1)
        | (meta_qc["n_strand"] > 1)
        | (meta_qc["n_fivemer"] > 1)
        | (meta_qc["n_background"] > 1)
    ]

    if len(bad) > 0:
        raise RuntimeError(
            f"{len(bad)} gene-site-sample groups have inconsistent "
            "site metadata. Gene-site pooling stopped."
        )

    gene_site = (
        df.groupby(
            [
                "sample",
                "group",
                "gene_id",
                "site",
            ],
            as_index=False,
            dropna=False,
        )
        .agg(
            coverage=(
                "coverage",
                "sum",
            ),
            modified_count=(
                "modified_count",
                "sum",
            ),
            n_transcripts_contributing=(
                "transcript_id",
                "nunique",
            ),
            chrom=(
                "chrom",
                "first",
            ),
            start=(
                "start",
                "first",
            ),
            end=(
                "end",
                "first",
            ),
            strand=(
                "strand",
                "first",
            ),
            fivemer=(
                "fivemer",
                "first",
            ),
            template_bg_percent=(
                "template_bg_percent",
                "first",
            ),
        )
    )

    gene_site["canonical_count"] = (
        gene_site["coverage"]
        - gene_site["modified_count"]
    )

    gene_site["percent_modified"] = safe_percent(
        gene_site["modified_count"],
        gene_site["coverage"],
    )

    gene_site[
        "background_corrected_percent"
    ] = (
        gene_site["percent_modified"]
        - gene_site["template_bg_percent"]
    ).clip(lower=0)

    return gene_site


# ============================================================
# 10. DESCRIPTIVE BURDENS
# ============================================================

def make_transcript_burden(
    transcript_site_df,
):
    df = transcript_site_df.copy()

    df["weighted_corrected_sum"] = (
        df["background_corrected_percent"]
        * df["coverage"]
    )

    burden = (
        df.groupby(
            [
                "sample",
                "group",
                "gene_id",
                "transcript_id",
            ],
            as_index=False,
            dropna=False,
        )
        .agg(
            total_coverage=(
                "coverage",
                "sum",
            ),
            total_modified_count=(
                "modified_count",
                "sum",
            ),
            total_canonical_count=(
                "canonical_count",
                "sum",
            ),
            n_sites=(
                "site",
                "nunique",
            ),
            weighted_corrected_sum=(
                "weighted_corrected_sum",
                "sum",
            ),
        )
    )

    burden["raw_percent_modified"] = safe_percent(
        burden["total_modified_count"],
        burden["total_coverage"],
    )

    burden[
        "weighted_corrected_percent"
    ] = (
        burden["weighted_corrected_sum"]
        / burden["total_coverage"]
    )

    return burden


def make_gene_burden(
    gene_site_df,
):
    df = gene_site_df.copy()

    df["weighted_corrected_sum"] = (
        df["background_corrected_percent"]
        * df["coverage"]
    )

    burden = (
        df.groupby(
            [
                "sample",
                "group",
                "gene_id",
            ],
            as_index=False,
            dropna=False,
        )
        .agg(
            total_coverage=(
                "coverage",
                "sum",
            ),
            total_modified_count=(
                "modified_count",
                "sum",
            ),
            total_canonical_count=(
                "canonical_count",
                "sum",
            ),
            n_sites=(
                "site",
                "nunique",
            ),
            weighted_corrected_sum=(
                "weighted_corrected_sum",
                "sum",
            ),
        )
    )

    burden["raw_percent_modified"] = safe_percent(
        burden["total_modified_count"],
        burden["total_coverage"],
    )

    burden[
        "weighted_corrected_percent"
    ] = (
        burden["weighted_corrected_sum"]
        / burden["total_coverage"]
    )

    return burden


# ============================================================
# 11. MAIN
# ============================================================

def main():
    OUTDIR.mkdir(
        parents=True,
        exist_ok=True,
    )

    samples = read_sample_table(
        SAMPLE_TABLE
    )

    sample_names = samples[
        "sample"
    ].tolist()

    for mod_name in MOD_CONFIG:
        for sample in sample_names:
            if sample not in CORRECTED_FILES[mod_name]:
                raise KeyError(
                    f"{mod_name}: missing corrected file mapping for {sample}"
                )

            f = Path(
                CORRECTED_FILES[
                    mod_name
                ][sample]
            )

            if not f.exists():
                raise FileNotFoundError(f)

    global_qc_rows = []

    for mod_name in MOD_CONFIG:
        print()
        print("#" * 90)
        print(
            f"MODIFICATION: {mod_name}"
        )
        print("#" * 90)

        mod_outdir = (
            OUTDIR
            / mod_name
        )

        mod_outdir.mkdir(
            parents=True,
            exist_ok=True,
        )

        site_info = build_candidate_sites(
            mod_name,
            sample_names,
        )

        site_info.to_csv(
            mod_outdir
            / f"{mod_name}.candidate_sites_from_corrected_tables.tsv",
            sep="\t",
            index=False,
        )

        print(
            "Candidate genomic-site union:",
            f"{len(site_info):,}",
        )

        all_transcript_site = []
        mod_qc_rows = []

        for _, row in samples.iterrows():
            sample = row["sample"]
            group = row["group"]
            assignment_path = row[
                "read_assignments"
            ]

            modcall_path = (
                MODKIT_CALL_DIR
                / f"{sample}.modkit_extract_calls.tsv"
            )

            if not modcall_path.exists():
                raise FileNotFoundError(
                    modcall_path
                )

            res, qc = process_one_sample_one_mod(
                sample=sample,
                group=group,
                mod_name=mod_name,
                modcall_path=modcall_path,
                assignment_path=assignment_path,
                site_info=site_info,
                outdir=mod_outdir,
            )

            mod_qc_rows.append(qc)
            global_qc_rows.append(qc)

            if not res.empty:
                all_transcript_site.append(
                    res
                )

        pd.DataFrame(
            mod_qc_rows
        ).to_csv(
            mod_outdir
            / f"{mod_name}.processing_qc.tsv",
            sep="\t",
            index=False,
        )

        if len(all_transcript_site) == 0:
            print(
                f"No transcript-site result for {mod_name}"
            )
            continue

        transcript_site_df = pd.concat(
            all_transcript_site,
            ignore_index=True,
        )

        transcript_site_file = (
            mod_outdir
            / f"{mod_name}.all_samples.transcript_site_counts.tsv"
        )

        transcript_site_df.to_csv(
            transcript_site_file,
            sep="\t",
            index=False,
        )

        # PRE-GTF-VALIDATION only.
        gene_site_df = make_gene_site_counts(
            transcript_site_df
        )

        gene_site_file = (
            mod_outdir
            / f"{mod_name}.all_samples.gene_site_counts.PRE_GTF_VALIDATION.tsv"
        )

        gene_site_df.to_csv(
            gene_site_file,
            sep="\t",
            index=False,
        )

        for sample in sample_names:
            x = gene_site_df[
                gene_site_df["sample"] == sample
            ].copy()

            x.to_csv(
                mod_outdir
                / f"{sample}.{mod_name}.gene_site_counts.PRE_GTF_VALIDATION.tsv",
                sep="\t",
                index=False,
            )

        tx_burden = make_transcript_burden(
            transcript_site_df
        )

        tx_burden.to_csv(
            mod_outdir
            / f"{mod_name}.transcript_burden_per_sample.PRE_GTF_VALIDATION.tsv",
            sep="\t",
            index=False,
        )

        gene_burden = make_gene_burden(
            gene_site_df
        )

        gene_burden.to_csv(
            mod_outdir
            / f"{mod_name}.gene_burden_per_sample.PRE_GTF_VALIDATION.tsv",
            sep="\t",
            index=False,
        )

        print()
        print(
            f"{mod_name} completed:"
        )

        print(
            "  transcript-site rows:",
            f"{len(transcript_site_df):,}",
        )

        print(
            "  gene-site rows:",
            f"{len(gene_site_df):,}",
        )

        print(
            "  transcript-site output:",
            transcript_site_file,
        )

        print(
            "  PRE-GTF gene-site output:",
            gene_site_file,
        )

    pd.DataFrame(
        global_qc_rows
    ).to_csv(
        OUTDIR
        / "ALL_MODIFICATIONS.processing_qc.tsv",
        sep="\t",
        index=False,
    )

    print()
    print("=" * 90)
    print("ALL DONE")
    print("=" * 90)

    print(
        "Output directory:",
        OUTDIR,
    )

    print()
    print(
        "IMPORTANT NEXT STEP:"
    )

    print(
        "Run the GTF/exon validation step before any final "
        "strict3of3 statistics or gene-NS/transcript-SIG screening."
    )


if __name__ == "__main__":
    main()
