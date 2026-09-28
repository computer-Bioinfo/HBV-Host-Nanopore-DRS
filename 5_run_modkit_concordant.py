#!/usr/bin/env python3
# -*- coding: utf-8 -*-
import argparse, shlex, shutil, subprocess
from pathlib import Path
import pandas as pd


def run(cmd):
    print(cmd)
    subprocess.run(cmd, shell=True, check=True, executable='/bin/bash')


def main():
    ap=argparse.ArgumentParser(description='Run modkit extract calls + pileup on concordant modBAMs.')
    ap.add_argument('--sample-table', default='samples.isoquant_assignment.count_gt0.tsv')
    ap.add_argument('--bam-dir', default='17_concordant_modbam')
    ap.add_argument('--reference', required=True)
    ap.add_argument('--outdir', default='18_concordant_modkit')
    ap.add_argument('--threads', type=int, default=18)
    args=ap.parse_args()
    if shutil.which('modkit') is None: raise RuntimeError('modkit not found in PATH')
    ref=Path(args.reference)
    if not ref.exists(): raise FileNotFoundError(ref)
    samples=pd.read_csv(args.sample_table, sep='\t', dtype=str)
    if 'sample' not in samples.columns: raise ValueError('sample table must contain sample')
    bamdir=Path(args.bam_dir); outdir=Path(args.outdir)
    extract=outdir/'extract_calls'; pileup=outdir/'pileup'
    extract.mkdir(parents=True, exist_ok=True); pileup.mkdir(parents=True, exist_ok=True)

    for sample in samples['sample'].astype(str):
        bam=bamdir/f'{sample}.concordant.primary.modtag.bam'
        if not bam.exists(): raise FileNotFoundError(bam)
        calls=extract/f'{sample}.modkit_extract_calls.tsv'
        run(f'modkit extract calls --mapped-only -t {args.threads} {shlex.quote(str(bam))} {shlex.quote(str(calls))}')
        run(f'modkit pileup {shlex.quote(str(bam))} {shlex.quote(str(pileup/(sample+".m6A_DRACH.bedmethyl.gz")))} --reference {shlex.quote(str(ref))} --modified-bases A:a --motif DRACH 2 --bgzf -t {args.threads}')
        run(f'modkit pileup {shlex.quote(str(bam))} {shlex.quote(str(pileup/(sample+".m5C.bedmethyl.gz")))} --reference {shlex.quote(str(ref))} --modified-bases C:m --bgzf -t {args.threads}')
        run(f'modkit pileup {shlex.quote(str(bam))} {shlex.quote(str(pileup/(sample+".Psi.bedmethyl.gz")))} --reference {shlex.quote(str(ref))} --modified-bases T:17802 --bgzf -t {args.threads}')


if __name__ == '__main__':
    main()
