#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import re
import shlex
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd


# ============================================================
# 0. Parameters
# ============================================================

SAMPLE_TABLE = "samples.isoquant_assignment.count_gt0.tsv"


GTF_FILE = (
    "plc_Mock_vs_HBV.extended_annotation.gtf"
)


OUTDIR = Path(
    "check_isoquant_vs_modbam_locus"
)

OUTDIR.mkdir(
    parents=True,
    exist_ok=True
)


THREADS = 18


# ------------------------------------------------------------
# SAM flags excluded:
#
# 4    unmapped
# 256  secondary
# 2048 supplementary
#
# total = 2308
# ------------------------------------------------------------

SAM_EXCLUDE_FLAGS = 2308



# ============================================================
# 1. Helper functions
# ============================================================

def clean_read_id(x):

    if pd.isna(x):
        return None

    x = str(x).strip().split()[0]

    if x.endswith("/1") or x.endswith("/2"):
        x = x[:-2]

    return x



def clean_tx_id(x):

    if pd.isna(x):
        return None

    x = str(x).strip()

    # remove anything after |
    x = x.split("|")[0]

    # remove Ensembl version
    # ENST00000123456.8 -> ENST00000123456
    m = re.match(
        r"^(.*)\.([0-9]+)$",
        x
    )

    if m:
        x = m.group(1)

    return x



def parse_gtf_attr(
    attr,
    key
):

    m = re.search(
        rf'{re.escape(key)} "([^"]+)"',
        str(attr)
    )

    if m:
        return m.group(1)

    return None



def run_cmd(cmd):

    print(cmd)

    subprocess.run(
        cmd,
        shell=True,
        check=True,
        executable="/bin/bash"
    )



def safe_pct(
    num,
    den
):

    if den is None or den == 0:
        return np.nan

    return (
        100.0 *
        num /
        den
    )



def cigar_ref_length(cigar):

    """
    Calculate reference-consuming length from SAM CIGAR.

    Reference-consuming operators:
        M
        D
        N
        =
        X

    Not reference-consuming:
        I
        S
        H
        P
    """

    if cigar is None or pd.isna(cigar):
        return np.nan

    cigar = str(cigar)

    if cigar == "*" or cigar == "":
        return np.nan


    total = 0


    for length, op in re.findall(
        r"(\d+)([MIDNSHP=X])",
        cigar
    ):

        if op in {
            "M",
            "D",
            "N",
            "=",
            "X"
        }:

            total += int(length)


    if total <= 0:
        return np.nan

    return total



# ============================================================
# 2. Load transcript genomic loci from GTF
#
# This version reads GTF line by line to reduce memory use.
# ============================================================

def load_gtf_transcript_loci(
    gtf_file
):

    print(
        "Loading GTF transcript loci..."
    )


    if not os.path.exists(
        gtf_file
    ):

        raise FileNotFoundError(
            f"GTF not found: {gtf_file}"
        )


    loci = {}


    with open(
        gtf_file,
        "r",
        encoding="utf-8"
    ) as f:


        for line in f:


            if (
                not line.strip()
                or line.startswith("#")
            ):
                continue


            parts = (
                line
                .rstrip("\n")
                .split("\t")
            )


            if len(parts) < 9:
                continue


            chrom = parts[0]

            feature = parts[2]


            # only exon records
            if feature != "exon":
                continue


            try:

                start = int(
                    parts[3]
                )

                end = int(
                    parts[4]
                )

            except ValueError:

                continue


            strand = parts[6]

            attr = parts[8]


            tx = parse_gtf_attr(
                attr,
                "transcript_id"
            )


            gene = parse_gtf_attr(
                attr,
                "gene_id"
            )


            if tx is None:
                continue


            tx_clean = clean_tx_id(
                tx
            )


            if tx_clean is None:
                continue


            rec = loci.get(
                tx_clean
            )


            if rec is None:

                loci[tx_clean] = {

                    "transcript_id_clean":
                        tx_clean,

                    "gtf_gene_id":
                        gene,

                    "gtf_chrom_set":
                        {chrom},

                    "gtf_strand_set":
                        {strand},

                    "gtf_tx_start":
                        start,

                    "gtf_tx_end":
                        end
                }


            else:

                rec[
                    "gtf_chrom_set"
                ].add(
                    chrom
                )


                rec[
                    "gtf_strand_set"
                ].add(
                    strand
                )


                rec[
                    "gtf_tx_start"
                ] = min(

                    rec[
                        "gtf_tx_start"
                    ],

                    start
                )


                rec[
                    "gtf_tx_end"
                ] = max(

                    rec[
                        "gtf_tx_end"
                    ],

                    end
                )


                if (
                    rec["gtf_gene_id"] is None
                    and gene is not None
                ):

                    rec[
                        "gtf_gene_id"
                    ] = gene



    rows = []


    for rec in loci.values():


        chroms = sorted(
            rec.pop(
                "gtf_chrom_set"
            )
        )


        strands = sorted(
            rec.pop(
                "gtf_strand_set"
            )
        )


        rec[
            "gtf_n_chrom"
        ] = len(
            chroms
        )


        rec[
            "gtf_n_strand"
        ] = len(
            strands
        )


        rec[
            "gtf_chrom"
        ] = (

            chroms[0]

            if len(chroms) == 1

            else ";".join(chroms)
        )


        rec[
            "gtf_strand"
        ] = (

            strands[0]

            if len(strands) == 1

            else ";".join(strands)
        )


        rec[
            "gtf_locus_unique"
        ] = (

            len(chroms) == 1

            and

            len(strands) == 1
        )


        rows.append(
            rec
        )



    tx_locus = pd.DataFrame(
        rows
    )


    if tx_locus.empty:

        raise RuntimeError(
            "No transcript exon loci were parsed from GTF."
        )


    print(
        "GTF transcripts:",
        tx_locus[
            "transcript_id_clean"
        ].nunique()
    )


    print(
        "GTF transcripts with non-unique chromosome/strand locus:",
        int(
            (
                ~tx_locus[
                    "gtf_locus_unique"
                ]
            ).sum()
        )
    )


    return tx_locus



# ============================================================
# 3. Extract primary mapped BAM alignments
#
# Only reads listed in assignment read-id file are extracted.
# ============================================================

def extract_primary_table(
    bam,
    read_id_file,
    out_tsv,
    threads=THREADS
):


    if not os.path.exists(
        bam
    ):

        raise FileNotFoundError(
            f"BAM not found: {bam}"
        )


    cmd = (

        "set -o pipefail; "

        f"samtools view "

        f"-@ {threads} "

        f"-N {shlex.quote(str(read_id_file))} "

        f"-F {SAM_EXCLUDE_FLAGS} "

        f"{shlex.quote(str(bam))} "

        f"| cut -f1-6 "

        f"> {shlex.quote(str(out_tsv))}"
    )


    run_cmd(
        cmd
    )


    cols = [

        "read_id",

        "flag",

        "chrom",

        "pos",

        "mapq",

        "cigar"
    ]


    if (

        not os.path.exists(
            out_tsv
        )

        or

        os.path.getsize(
            out_tsv
        ) == 0

    ):

        return pd.DataFrame(
            columns=cols
        )


    df = pd.read_csv(

        out_tsv,

        sep="\t",

        header=None,

        names=cols,

        dtype=str,

        low_memory=False
    )


    df[
        "read_id"
    ] = df[
        "read_id"
    ].map(
        clean_read_id
    )


    df[
        "flag"
    ] = pd.to_numeric(

        df[
            "flag"
        ],

        errors="coerce"
    )


    df[
        "pos"
    ] = pd.to_numeric(

        df[
            "pos"
        ],

        errors="coerce"
    )


    df[
        "mapq"
    ] = pd.to_numeric(

        df[
            "mapq"
        ],

        errors="coerce"
    )


    df[
        "chrom"
    ] = (

        df[
            "chrom"
        ]

        .astype(str)

        .str.strip()
    )


    df[
        "cigar"
    ] = (

        df[
            "cigar"
        ]

        .astype(str)

        .str.strip()
    )


    # --------------------------------------------------------
    # SAM flag 16:
    # reverse-strand alignment
    # --------------------------------------------------------

    flag_int = (

        df[
            "flag"
        ]

        .fillna(0)

        .astype(
            np.int64
        )
    )


    df[
        "bam_strand"
    ] = np.where(

        (
            flag_int &
            16
        ) != 0,

        "-",

        "+"
    )


    # --------------------------------------------------------
    # Calculate alignment reference length
    # --------------------------------------------------------

    df[
        "ref_len"
    ] = (

        df[
            "cigar"
        ]

        .map(
            cigar_ref_length
        )
    )


    # SAM POS is 1-based leftmost alignment coordinate.
    #
    # ref_end is inclusive.
    df[
        "ref_end"
    ] = np.where(

        df[
            "pos"
        ].notna()

        &

        pd.to_numeric(

            df[
                "ref_len"
            ],

            errors="coerce"

        ).notna(),

        df[
            "pos"
        ]

        +

        pd.to_numeric(

            df[
                "ref_len"
            ],

            errors="coerce"

        )

        -

        1,

        np.nan
    )


    return df



# ============================================================
# 4. Main
# ============================================================

def main():


    # --------------------------------------------------------
    # Basic dependency check
    # --------------------------------------------------------

    if shutil.which(
        "samtools"
    ) is None:

        raise RuntimeError(
            "samtools not found in PATH."
        )


    if not os.path.exists(
        SAMPLE_TABLE
    ):

        raise FileNotFoundError(
            SAMPLE_TABLE
        )



    # ========================================================
    # Read sample table
    # ========================================================

    samples = pd.read_csv(

        SAMPLE_TABLE,

        sep="\t",

        dtype=str
    )


    samples.columns = [

        str(c).strip()

        for c in samples.columns
    ]


    required = {

        "sample",

        "isoquant_bam",

        "unfiltered_modbam",

        "read_assignments"
    }


    missing = (

        required

        -

        set(
            samples.columns
        )
    )


    if missing:

        raise ValueError(

            f"{SAMPLE_TABLE} missing columns: "
            f"{sorted(missing)}\n"

            f"Required: "
            f"{sorted(required)}"
        )


    for col in [

        "isoquant_bam",

        "unfiltered_modbam",

        "read_assignments"

    ]:

        samples[
            col
        ] = (

            samples[
                col
            ]

            .astype(str)

            .str.replace(
                "\r",
                "",
                regex=False
            )

            .str.strip()
        )



    # ========================================================
    # Load GTF
    # ========================================================

    tx_locus = (
        load_gtf_transcript_loci(
            GTF_FILE
        )
    )


    summary_rows = []



    # ========================================================
    # Process samples
    # ========================================================

    for _, row in samples.iterrows():


        sample = str(
            row[
                "sample"
            ]
        ).strip()


        iso_bam = str(
            row[
                "isoquant_bam"
            ]
        ).strip()


        mod_bam = str(
            row[
                "unfiltered_modbam"
            ]
        ).strip()


        assignment_file = str(
            row[
                "read_assignments"
            ]
        ).strip()



        print(
            "\n"
            +
            "=" * 78
        )

        print(
            "Sample:",
            sample
        )

        print(
            "=" * 78
        )


        print(
            "IsoQuant BAM:",
            iso_bam
        )


        print(
            "modBAM      :",
            mod_bam
        )


        print(
            "Assignment  :",
            assignment_file
        )



        # ====================================================
        # Read assignment
        # ====================================================

        if not os.path.exists(
            assignment_file
        ):

            raise FileNotFoundError(

                f"Assignment file not found: "
                f"{assignment_file}"
            )


        assignment = pd.read_csv(

            assignment_file,

            sep="\t",

            dtype=str,

            low_memory=False
        )


        assignment.columns = [

            str(c).strip()

            for c in assignment.columns
        ]


        if (
            "read_id"
            not in
            assignment.columns

            or

            "transcript_id"
            not in
            assignment.columns
        ):

            raise ValueError(

                f"{assignment_file} must contain "
                f"read_id and transcript_id.\n"

                f"Columns: "
                f"{assignment.columns.tolist()}"
            )


        if (
            "gene_id"
            not in
            assignment.columns
        ):

            assignment[
                "gene_id"
            ] = pd.NA



        assignment[
            "read_id"
        ] = (

            assignment[
                "read_id"
            ]

            .map(
                clean_read_id
            )
        )


        assignment[
            "transcript_id_clean"
        ] = (

            assignment[
                "transcript_id"
            ]

            .map(
                clean_tx_id
            )
        )


        assignment = (

            assignment

            .dropna(
                subset=[
                    "read_id",
                    "transcript_id_clean"
                ]
            )

            .copy()
        )



        # ====================================================
        # Verify one read -> one transcript
        # ====================================================

        n_tx_per_read = (

            assignment

            .groupby(
                "read_id"
            )[
                "transcript_id_clean"
            ]

            .nunique()
        )


        n_multi_assignment = int(

            (
                n_tx_per_read >
                1
            ).sum()
        )


        if (
            n_multi_assignment >
            0
        ):

            multi_ids = set(

                n_tx_per_read[
                    n_tx_per_read >
                    1
                ].index
            )


            assignment[
                assignment[
                    "read_id"
                ].isin(
                    multi_ids
                )
            ].to_csv(

                OUTDIR /
                f"{sample}.assignment_multi_transcript_reads.tsv",

                sep="\t",

                index=False
            )


            print(

                "WARNING: assignment reads mapping to >1 transcript:",

                n_multi_assignment
            )



        # For this diagnostic:
        # retain only one-read-one-transcript reads.

        one_tx_reads = set(

            n_tx_per_read[
                n_tx_per_read ==
                1
            ].index
        )


        assignment = (

            assignment[

                assignment[
                    "read_id"
                ].isin(
                    one_tx_reads
                )
            ]

            .copy()
        )


        assignment = (

            assignment

            .drop_duplicates(
                subset=[
                    "read_id"
                ],
                keep="first"
            )
        )


        print(
            "Assignment reads:",
            len(
                assignment
            )
        )



        # ====================================================
        # Write assignment read IDs
        # ====================================================

        read_file = (

            OUTDIR /

            f"{sample}.assignment.read_ids.txt"
        )


        (

            assignment[
                "read_id"
            ]

            .drop_duplicates()

            .sort_values()

            .to_csv(

                read_file,

                index=False,

                header=False
            )
        )



        # ====================================================
        # Extract primary alignments
        # ====================================================

        iso_sam = (

            OUTDIR /

            f"{sample}.isoquant.primary.sam6.tsv"
        )


        mod_sam = (

            OUTDIR /

            f"{sample}.modbam.primary.sam6.tsv"
        )


        print(
            "Extracting IsoQuant BAM alignments..."
        )


        iso = extract_primary_table(

            iso_bam,

            read_file,

            iso_sam
        )


        print(
            "Extracting modBAM alignments..."
        )


        mod = extract_primary_table(

            mod_bam,

            read_file,

            mod_sam
        )


        print(

            "IsoQuant primary alignment rows:",

            len(
                iso
            )
        )


        print(

            "modBAM primary alignment rows:",

            len(
                mod
            )
        )



        # ====================================================
        # Primary duplicate check
        # ====================================================

        if (
            len(iso) >
            0
        ):

            iso_n = (

                iso

                .groupby(
                    "read_id"
                )

                .size()
            )

        else:

            iso_n = pd.Series(
                dtype="int64"
            )



        if (
            len(mod) >
            0
        ):

            mod_n = (

                mod

                .groupby(
                    "read_id"
                )

                .size()
            )

        else:

            mod_n = pd.Series(
                dtype="int64"
            )



        n_iso_multi_primary = int(

            (
                iso_n >
                1
            ).sum()
        )


        n_mod_multi_primary = int(

            (
                mod_n >
                1
            ).sum()
        )



        print(

            "IsoQuant BAM reads with >1 primary record:",

            n_iso_multi_primary
        )


        print(

            "modBAM reads with >1 primary record:",

            n_mod_multi_primary
        )



        if (
            n_iso_multi_primary >
            0
        ):

            (

                iso_n[
                    iso_n >
                    1
                ]

                .reset_index(
                    name=
                    "n_primary_records"
                )

                .to_csv(

                    OUTDIR /
                    f"{sample}.isoquant.multiple_primary_reads.tsv",

                    sep="\t",

                    index=False
                )
            )



        if (
            n_mod_multi_primary >
            0
        ):

            (

                mod_n[
                    mod_n >
                    1
                ]

                .reset_index(
                    name=
                    "n_primary_records"
                )

                .to_csv(

                    OUTDIR /
                    f"{sample}.modbam.multiple_primary_reads.tsv",

                    sep="\t",

                    index=False
                )
            )



        # ====================================================
        # Keep one primary alignment per read
        #
        # If multiple exist unexpectedly:
        # retain highest MAPQ for diagnosis.
        # ====================================================

        if (
            len(iso) >
            0
        ):

            iso = (

                iso

                .sort_values(

                    [
                        "read_id",
                        "mapq"
                    ],

                    ascending=[
                        True,
                        False
                    ]
                )

                .drop_duplicates(

                    "read_id",

                    keep="first"
                )

                .copy()
            )



        if (
            len(mod) >
            0
        ):

            mod = (

                mod

                .sort_values(

                    [
                        "read_id",
                        "mapq"
                    ],

                    ascending=[
                        True,
                        False
                    ]
                )

                .drop_duplicates(

                    "read_id",

                    keep="first"
                )

                .copy()
            )



        print(

            "Unique IsoQuant primary reads:",

            iso[
                "read_id"
            ].nunique()

            if len(iso) >
            0

            else 0
        )


        print(

            "Unique modBAM primary reads:",

            mod[
                "read_id"
            ].nunique()

            if len(mod) >
            0

            else 0
        )



        # ====================================================
        # Rename BAM columns
        # ====================================================

        iso = iso.rename(

            columns={

                "flag":
                    "iso_flag",

                "chrom":
                    "iso_chrom",

                "pos":
                    "iso_pos",

                "mapq":
                    "iso_mapq",

                "cigar":
                    "iso_cigar",

                "bam_strand":
                    "iso_strand",

                "ref_len":
                    "iso_ref_len",

                "ref_end":
                    "iso_ref_end"
            }
        )



        mod = mod.rename(

            columns={

                "flag":
                    "mod_flag",

                "chrom":
                    "mod_chrom",

                "pos":
                    "mod_pos",

                "mapq":
                    "mod_mapq",

                "cigar":
                    "mod_cigar",

                "bam_strand":
                    "mod_strand",

                "ref_len":
                    "mod_ref_len",

                "ref_end":
                    "mod_ref_end"
            }
        )



        # ====================================================
        # Join:
        #
        # assignment
        # + GTF transcript locus
        # + IsoQuant BAM
        # + modBAM
        # ====================================================

        assignment_core = (

            assignment[
                [
                    "read_id",
                    "gene_id",
                    "transcript_id",
                    "transcript_id_clean"
                ]
            ]

            .copy()
        )



        qc = (

            assignment_core

            .merge(

                tx_locus,

                on=
                    "transcript_id_clean",

                how=
                    "left"
            )

            .merge(

                iso[
                    [
                        "read_id",
                        "iso_flag",
                        "iso_chrom",
                        "iso_pos",
                        "iso_ref_end",
                        "iso_mapq",
                        "iso_cigar",
                        "iso_strand"
                    ]
                ],

                on=
                    "read_id",

                how=
                    "left"
            )

            .merge(

                mod[
                    [
                        "read_id",
                        "mod_flag",
                        "mod_chrom",
                        "mod_pos",
                        "mod_ref_end",
                        "mod_mapq",
                        "mod_cigar",
                        "mod_strand"
                    ]
                ],

                on=
                    "read_id",

                how=
                    "left"
            )
        )



        # ====================================================
        # Presence QC
        # ====================================================

        qc[
            "gtf_found"
        ] = (

            qc[
                "gtf_chrom"
            ].notna()
        )


        qc[
            "gtf_unique_locus"
        ] = (

            qc[
                "gtf_locus_unique"
            ]

            .fillna(
                False
            )

            .astype(
                bool
            )
        )


        qc[
            "iso_found"
        ] = (

            qc[
                "iso_chrom"
            ].notna()
        )


        qc[
            "mod_found"
        ] = (

            qc[
                "mod_chrom"
            ].notna()
        )


        qc[
            "both_bam_found"
        ] = (

            qc[
                "iso_found"
            ]

            &

            qc[
                "mod_found"
            ]
        )



        # ====================================================
        # Chromosome comparison
        # ====================================================

        qc[
            "gtf_vs_iso_chr"
        ] = (

            qc[
                "gtf_found"
            ]

            &

            qc[
                "iso_found"
            ]

            &

            (
                qc[
                    "gtf_chrom"
                ]

                ==

                qc[
                    "iso_chrom"
                ]
            )
        )



        qc[
            "gtf_vs_mod_chr"
        ] = (

            qc[
                "gtf_found"
            ]

            &

            qc[
                "mod_found"
            ]

            &

            (
                qc[
                    "gtf_chrom"
                ]

                ==

                qc[
                    "mod_chrom"
                ]
            )
        )



        qc[
            "iso_vs_mod_chr"
        ] = (

            qc[
                "iso_found"
            ]

            &

            qc[
                "mod_found"
            ]

            &

            (
                qc[
                    "iso_chrom"
                ]

                ==

                qc[
                    "mod_chrom"
                ]
            )
        )



        # ====================================================
        # Strand comparison
        # ====================================================

        qc[
            "gtf_vs_iso_strand"
        ] = (

            qc[
                "gtf_found"
            ]

            &

            qc[
                "iso_found"
            ]

            &

            (
                qc[
                    "gtf_strand"
                ]

                ==

                qc[
                    "iso_strand"
                ]
            )
        )



        qc[
            "gtf_vs_mod_strand"
        ] = (

            qc[
                "gtf_found"
            ]

            &

            qc[
                "mod_found"
            ]

            &

            (
                qc[
                    "gtf_strand"
                ]

                ==

                qc[
                    "mod_strand"
                ]
            )
        )



        qc[
            "iso_vs_mod_strand"
        ] = (

            qc[
                "iso_found"
            ]

            &

            qc[
                "mod_found"
            ]

            &

            (
                qc[
                    "iso_strand"
                ]

                ==

                qc[
                    "mod_strand"
                ]
            )
        )



        qc[
            "iso_vs_mod_same_chr_strand"
        ] = (

            qc[
                "iso_vs_mod_chr"
            ]

            &

            qc[
                "iso_vs_mod_strand"
            ]
        )



        # ====================================================
        # Does BAM alignment overlap transcript genomic span?
        #
        # More robust than checking alignment start only.
        # ====================================================

        qc[
            "iso_alignment_overlaps_tx_span"
        ] = (

            qc[
                "gtf_found"
            ]

            &

            qc[
                "iso_found"
            ]

            &

            (
                qc[
                    "gtf_chrom"
                ]

                ==

                qc[
                    "iso_chrom"
                ]
            )

            &

            qc[
                "iso_pos"
            ].notna()

            &

            qc[
                "iso_ref_end"
            ].notna()

            &

            (
                qc[
                    "iso_pos"
                ]

                <=

                qc[
                    "gtf_tx_end"
                ]
            )

            &

            (
                qc[
                    "iso_ref_end"
                ]

                >=

                qc[
                    "gtf_tx_start"
                ]
            )
        )



        qc[
            "mod_alignment_overlaps_tx_span"
        ] = (

            qc[
                "gtf_found"
            ]

            &

            qc[
                "mod_found"
            ]

            &

            (
                qc[
                    "gtf_chrom"
                ]

                ==

                qc[
                    "mod_chrom"
                ]
            )

            &

            qc[
                "mod_pos"
            ].notna()

            &

            qc[
                "mod_ref_end"
            ].notna()

            &

            (
                qc[
                    "mod_pos"
                ]

                <=

                qc[
                    "gtf_tx_end"
                ]
            )

            &

            (
                qc[
                    "mod_ref_end"
                ]

                >=

                qc[
                    "gtf_tx_start"
                ]
            )
        )



        # ====================================================
        # IsoQuant BAM vs modBAM start-coordinate difference
        #
        # Only meaningful when chromosome matches.
        # ====================================================

        qc[
            "iso_mod_start_abs_diff"
        ] = np.where(

            qc[
                "iso_vs_mod_chr"
            ]

            &

            qc[
                "iso_pos"
            ].notna()

            &

            qc[
                "mod_pos"
            ].notna(),

            (

                qc[
                    "iso_pos"
                ]

                -

                qc[
                    "mod_pos"
                ]

            ).abs(),

            np.nan
        )



        qc[
            "iso_mod_start_within_10bp"
        ] = (

            qc[
                "iso_vs_mod_chr"
            ]

            &

            qc[
                "iso_mod_start_abs_diff"
            ].notna()

            &

            (
                qc[
                    "iso_mod_start_abs_diff"
                ]

                <=
                10
            )
        )



        qc[
            "iso_mod_start_within_100bp"
        ] = (

            qc[
                "iso_vs_mod_chr"
            ]

            &

            qc[
                "iso_mod_start_abs_diff"
            ].notna()

            &

            (
                qc[
                    "iso_mod_start_abs_diff"
                ]

                <=
                100
            )
        )



        # ====================================================
        # Diagnostic classification
        # ====================================================

        qc[
            "diagnostic_class"
        ] = np.select(

            [

                ~qc[
                    "gtf_found"
                ],

                ~qc[
                    "iso_found"
                ],

                ~qc[
                    "mod_found"
                ],

                (
                    qc[
                        "gtf_vs_iso_chr"
                    ]

                    &

                    qc[
                        "gtf_vs_mod_chr"
                    ]

                    &

                    qc[
                        "iso_vs_mod_chr"
                    ]
                ),

                (
                    qc[
                        "gtf_vs_iso_chr"
                    ]

                    &

                    ~qc[
                        "gtf_vs_mod_chr"
                    ]
                ),

                (
                    ~qc[
                        "gtf_vs_iso_chr"
                    ]

                    &

                    qc[
                        "iso_vs_mod_chr"
                    ]
                ),

                ~qc[
                    "iso_vs_mod_chr"
                ]
            ],


            [

                "GTF transcript not found",

                "IsoQuant BAM primary alignment missing",

                "modBAM primary alignment missing",

                "All chromosome loci agree",

                "GTF/IsoQuant agree; modBAM differs",

                "IsoQuant/modBAM agree; transcript GTF differs",

                "IsoQuant BAM and modBAM differ"
            ],


            default=
                "Other"
        )



        # ====================================================
        # Write detailed QC table
        # ====================================================

        qc_out = (

            OUTDIR /

            f"{sample}.alignment_locus_qc.tsv"
        )


        qc.to_csv(

            qc_out,

            sep="\t",

            index=False
        )



        # ====================================================
        # Export IsoQuant BAM vs modBAM chromosome mismatches
        # ====================================================

        (

            qc[

                qc[
                    "both_bam_found"
                ]

                &

                ~qc[
                    "iso_vs_mod_chr"
                ]

            ]

            .to_csv(

                OUTDIR /
                f"{sample}.isoquant_vs_modbam_chr_mismatch.tsv",

                sep="\t",

                index=False
            )
        )



        # ====================================================
        # Export GTF vs modBAM chromosome mismatches
        # ====================================================

        (

            qc[

                qc[
                    "gtf_found"
                ]

                &

                qc[
                    "mod_found"
                ]

                &

                ~qc[
                    "gtf_vs_mod_chr"
                ]

            ]

            .to_csv(

                OUTDIR /
                f"{sample}.gtf_vs_modbam_chr_mismatch.tsv",

                sep="\t",

                index=False
            )
        )



        # ====================================================
        # Chromosome confusion table
        #
        # IsoQuant BAM chromosome vs modBAM chromosome
        # ====================================================

        confusion = (

            qc[
                qc[
                    "both_bam_found"
                ]
            ]

            .groupby(

                [
                    "iso_chrom",
                    "mod_chrom"
                ],

                dropna=False
            )

            .size()

            .reset_index(
                name=
                    "n_reads"
            )

            .sort_values(

                "n_reads",

                ascending=False
            )
        )


        confusion.to_csv(

            OUTDIR /
            f"{sample}.isoquant_vs_modbam_chromosome_confusion.tsv",

            sep="\t",

            index=False
        )



        # ====================================================
        # Diagnostic class summary
        # ====================================================

        class_summary = (

            qc[
                "diagnostic_class"
            ]

            .value_counts(
                dropna=False
            )

            .rename_axis(
                "diagnostic_class"
            )

            .reset_index(
                name=
                    "n_reads"
            )
        )


        class_summary.to_csv(

            OUTDIR /
            f"{sample}.diagnostic_class_summary.tsv",

            sep="\t",

            index=False
        )



        # ====================================================
        # Summary statistics
        # ====================================================

        n_assignment = len(
            qc
        )


        n_gtf = int(

            qc[
                "gtf_found"
            ].sum()
        )


        n_iso = int(

            qc[
                "iso_found"
            ].sum()
        )


        n_mod = int(

            qc[
                "mod_found"
            ].sum()
        )


        n_both = int(

            qc[
                "both_bam_found"
            ].sum()
        )



        # denominators

        den_gtf_iso = int(

            (
                qc[
                    "gtf_found"
                ]

                &

                qc[
                    "iso_found"
                ]
            ).sum()
        )


        den_gtf_mod = int(

            (
                qc[
                    "gtf_found"
                ]

                &

                qc[
                    "mod_found"
                ]
            ).sum()
        )


        den_iso_mod = (
            n_both
        )



        # chromosome matches

        n_gtf_iso_chr = int(

            qc[
                "gtf_vs_iso_chr"
            ].sum()
        )


        n_gtf_mod_chr = int(

            qc[
                "gtf_vs_mod_chr"
            ].sum()
        )


        n_iso_mod_chr = int(

            qc[
                "iso_vs_mod_chr"
            ].sum()
        )



        # same chromosome denominators

        den_gtf_iso_same_chr = int(

            (

                qc[
                    "gtf_found"
                ]

                &

                qc[
                    "iso_found"
                ]

                &

                (
                    qc[
                        "gtf_chrom"
                    ]

                    ==

                    qc[
                        "iso_chrom"
                    ]
                )

            ).sum()
        )


        den_gtf_mod_same_chr = int(

            (

                qc[
                    "gtf_found"
                ]

                &

                qc[
                    "mod_found"
                ]

                &

                (
                    qc[
                        "gtf_chrom"
                    ]

                    ==

                    qc[
                        "mod_chrom"
                    ]
                )

            ).sum()
        )


        den_iso_mod_same_chr = int(

            qc[
                "iso_vs_mod_chr"
            ].sum()
        )



        # strand matches among same chromosome

        n_gtf_iso_strand_same_chr = int(

            (

                qc[
                    "gtf_vs_iso_chr"
                ]

                &

                qc[
                    "gtf_vs_iso_strand"
                ]

            ).sum()
        )


        n_gtf_mod_strand_same_chr = int(

            (

                qc[
                    "gtf_vs_mod_chr"
                ]

                &

                qc[
                    "gtf_vs_mod_strand"
                ]

            ).sum()
        )


        n_iso_mod_strand_same_chr = int(

            (

                qc[
                    "iso_vs_mod_chr"
                ]

                &

                qc[
                    "iso_vs_mod_strand"
                ]

            ).sum()
        )



        summary_rows.append({

            "sample":
                sample,


            "n_assignment_reads":
                n_assignment,


            "n_assignment_multi_transcript_removed_for_qc":
                n_multi_assignment,


            "n_gtf_found":
                n_gtf,


            "n_iso_found":
                n_iso,


            "n_mod_found":
                n_mod,


            "n_both_bam_found":
                n_both,


            "n_iso_multiple_primary":
                n_iso_multi_primary,


            "n_mod_multiple_primary":
                n_mod_multi_primary,


            # -----------------------------------------------
            # GTF vs IsoQuant BAM chromosome
            # -----------------------------------------------

            "n_gtf_vs_iso_chr_match":
                n_gtf_iso_chr,


            "pct_gtf_vs_iso_chr_match":
                safe_pct(
                    n_gtf_iso_chr,
                    den_gtf_iso
                ),


            # -----------------------------------------------
            # GTF vs modBAM chromosome
            # -----------------------------------------------

            "n_gtf_vs_mod_chr_match":
                n_gtf_mod_chr,


            "pct_gtf_vs_mod_chr_match":
                safe_pct(
                    n_gtf_mod_chr,
                    den_gtf_mod
                ),


            # -----------------------------------------------
            # IsoQuant BAM vs modBAM chromosome
            # -----------------------------------------------

            "n_iso_vs_mod_chr_match":
                n_iso_mod_chr,


            "pct_iso_vs_mod_chr_match":
                safe_pct(
                    n_iso_mod_chr,
                    den_iso_mod
                ),


            # -----------------------------------------------
            # strand match
            # -----------------------------------------------

            "n_gtf_vs_iso_strand_match_among_same_chr":
                n_gtf_iso_strand_same_chr,


            "pct_gtf_vs_iso_strand_match_among_same_chr":
                safe_pct(

                    n_gtf_iso_strand_same_chr,

                    den_gtf_iso_same_chr
                ),


            "n_gtf_vs_mod_strand_match_among_same_chr":
                n_gtf_mod_strand_same_chr,


            "pct_gtf_vs_mod_strand_match_among_same_chr":
                safe_pct(

                    n_gtf_mod_strand_same_chr,

                    den_gtf_mod_same_chr
                ),


            "n_iso_vs_mod_strand_match_among_same_chr":
                n_iso_mod_strand_same_chr,


            "pct_iso_vs_mod_strand_match_among_same_chr":
                safe_pct(

                    n_iso_mod_strand_same_chr,

                    den_iso_mod_same_chr
                ),


            # -----------------------------------------------
            # alignment overlaps transcript genomic span
            # -----------------------------------------------

            "n_iso_alignment_overlaps_tx_span":
                int(

                    qc[
                        "iso_alignment_overlaps_tx_span"
                    ].sum()
                ),


            "pct_iso_alignment_overlaps_tx_span":
                safe_pct(

                    int(

                        qc[
                            "iso_alignment_overlaps_tx_span"
                        ].sum()
                    ),

                    den_gtf_iso
                ),


            "n_mod_alignment_overlaps_tx_span":
                int(

                    qc[
                        "mod_alignment_overlaps_tx_span"
                    ].sum()
                ),


            "pct_mod_alignment_overlaps_tx_span":
                safe_pct(

                    int(

                        qc[
                            "mod_alignment_overlaps_tx_span"
                        ].sum()
                    ),

                    den_gtf_mod
                ),


            # -----------------------------------------------
            # BAM start coordinate agreement
            # -----------------------------------------------

            "n_iso_mod_start_within_10bp":
                int(

                    qc[
                        "iso_mod_start_within_10bp"
                    ].sum()
                ),


            "pct_iso_mod_start_within_10bp_among_same_chr":
                safe_pct(

                    int(

                        qc[
                            "iso_mod_start_within_10bp"
                        ].sum()
                    ),

                    den_iso_mod_same_chr
                ),


            "n_iso_mod_start_within_100bp":
                int(

                    qc[
                        "iso_mod_start_within_100bp"
                    ].sum()
                ),


            "pct_iso_mod_start_within_100bp_among_same_chr":
                safe_pct(

                    int(

                        qc[
                            "iso_mod_start_within_100bp"
                        ].sum()
                    ),

                    den_iso_mod_same_chr
                )
        })



        # ====================================================
        # Print key results
        # ====================================================

        print(
            "\nKEY RESULTS"
        )

        print(
            "-----------"
        )


        print(

            f"GTF vs IsoQuant BAM chromosome match: "

            f"{n_gtf_iso_chr}/"
            f"{den_gtf_iso} "

            f"("
            f"{safe_pct(n_gtf_iso_chr, den_gtf_iso):.2f}%"
            f")"
        )


        print(

            f"GTF vs modBAM chromosome match:       "

            f"{n_gtf_mod_chr}/"
            f"{den_gtf_mod} "

            f"("
            f"{safe_pct(n_gtf_mod_chr, den_gtf_mod):.2f}%"
            f")"
        )


        print(

            f"IsoQuant BAM vs modBAM chromosome match: "

            f"{n_iso_mod_chr}/"
            f"{den_iso_mod} "

            f"("
            f"{safe_pct(n_iso_mod_chr, den_iso_mod):.2f}%"
            f")"
        )


        print(

            f"IsoQuant BAM vs modBAM strand match "
            f"among same-chromosome reads: "

            f"{n_iso_mod_strand_same_chr}/"
            f"{den_iso_mod_same_chr} "

            f"("
            f"{safe_pct(n_iso_mod_strand_same_chr, den_iso_mod_same_chr):.2f}%"
            f")"
        )


        print(
            "Detailed QC:",
            qc_out
        )



    # ========================================================
    # Final summary
    # ========================================================

    summary = pd.DataFrame(
        summary_rows
    )


    out_summary = (

        OUTDIR /

        "alignment_locus_qc_summary.tsv"
    )


    summary.to_csv(

        out_summary,

        sep="\t",

        index=False
    )



    print(
        "\n"
        +
        "=" * 78
    )


    print(
        "FINAL SUMMARY"
    )


    print(
        "=" * 78
    )



    if not summary.empty:


        key_cols = [

            "sample",

            "n_assignment_reads",

            "pct_gtf_vs_iso_chr_match",

            "pct_gtf_vs_mod_chr_match",

            "pct_iso_vs_mod_chr_match",

            "pct_iso_vs_mod_strand_match_among_same_chr",

            "pct_iso_alignment_overlaps_tx_span",

            "pct_mod_alignment_overlaps_tx_span"
        ]


        print(

            summary[
                key_cols
            ].to_string(

                index=False
            )
        )



    print(
        "\nOutput directory:",
        OUTDIR
    )


    print(
        "Summary file:",
        out_summary
    )



if __name__ == "__main__":

    main()
