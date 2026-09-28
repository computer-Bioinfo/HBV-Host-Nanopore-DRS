#!/usr/bin/env python3
# -*- coding: utf-8 -*-
import argparse, shlex, shutil, subprocess
from pathlib import Path
import pandas as pd


def run(cmd, capture=False):
    print(cmd)
    p = subprocess.run(cmd, shell=True, check=True, executable='/bin/bash', text=True,
                       stdout=subprocess.PIPE if capture else None,
                       stderr=subprocess.PIPE if capture else None)
    return p.stdout.strip() if capture else None


def main():
    ap = argparse.ArgumentParser(description='Build alignment-concordant primary MM/ML modBAMs.')
    ap.add_argument('--sample-table', default='samples.isoquant_assignment.count_gt0.tsv')
    ap.add_argument('--read-id-dir', default='16_alignment_concordant_read_ids')
    ap.add_argument('--outdir', default='17_concordant_modbam')
    ap.add_argument('--threads', type=int, default=18)
    args = ap.parse_args()

    if shutil.which('samtools') is None:
        raise RuntimeError('samtools not found in PATH')

    samples = pd.read_csv(args.sample_table, sep='\t', dtype=str)
    missing = {'sample','unfiltered_modbam'} - set(samples.columns)
    if missing:
        raise ValueError(f'sample table missing: {sorted(missing)}')

    iddir = Path(args.read_id_dir)
    outdir = Path(args.outdir); outdir.mkdir(parents=True, exist_ok=True)
    stats=[]

    for _,r in samples.iterrows():
        sample=str(r['sample']).strip(); inbam=Path(str(r['unfiltered_modbam']).strip())
        ids=iddir/f'{sample}.concordant.read_ids.txt'
        outbam=outdir/f'{sample}.concordant.primary.modtag.bam'
        if not inbam.exists(): raise FileNotFoundError(inbam)
        if not ids.exists(): raise FileNotFoundError(ids)
        n_requested=sum(1 for x in open(ids, encoding='utf-8') if x.strip())
        if n_requested==0: raise RuntimeError(f'{sample}: no concordant read IDs')

        # -F 2308 excludes unmapped(4), secondary(256), supplementary(2048).
        cmd=(f'set -o pipefail; samtools view -@ {args.threads} -N {shlex.quote(str(ids))} '
             f'-F 2308 -u {shlex.quote(str(inbam))} | '
             f'samtools sort -@ {args.threads} -o {shlex.quote(str(outbam))} -')
        run(cmd)
        run(f'samtools index -@ {args.threads} {shlex.quote(str(outbam))}')
        n_records=int(run(f'samtools view -c -F 2308 {shlex.quote(str(outbam))}', True) or 0)
        n_unique=int(run(f"samtools view {shlex.quote(str(outbam))} | cut -f1 | sort -u | wc -l", True) or 0)
        tag_n=int(run(f"samtools view {shlex.quote(str(outbam))} | head -n 1000 | awk 'BEGIN{{n=0}} /MM:Z:|ML:B:/{{n++}} END{{print n}}'", True) or 0)
        frac=n_unique/n_requested if n_requested else float('nan')
        stats.append({'sample':sample,'requested_concordant_read_ids':n_requested,'primary_records_in_output':n_records,'unique_read_ids_in_output':n_unique,'fraction_requested_recovered':frac,'tagged_records_among_first_1000':tag_n,'output_bam':str(outbam)})
        print(f'{sample}: requested={n_requested:,}, recovered={n_unique:,}, fraction={frac:.6f}, tagged(first1000)={tag_n}')
        if n_unique==0: raise RuntimeError(f'{sample}: output BAM contains no reads')

    pd.DataFrame(stats).to_csv(outdir/'concordant_modbam_build_stats.tsv', sep='\t', index=False)


if __name__ == '__main__':
    main()
