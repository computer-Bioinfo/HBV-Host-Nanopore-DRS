#!/usr/bin/env python3
# -*- coding: utf-8 -*-
import argparse, re
from bisect import bisect_right
from pathlib import Path
import numpy as np
import pandas as pd

MOD_FILES={
    'm6A_DRACH':'m6A_DRACH.all_samples.transcript_site_counts.tsv',
    'm5C':'m5C.all_samples.transcript_site_counts.tsv',
    'Psi':'Psi.all_samples.transcript_site_counts.tsv'
}

def norm_id(x):
    if pd.isna(x): return None
    x=str(x).strip().split('|')[0]
    return re.sub(r'\.[0-9]+$','',x)

def attr(s,key):
    m=re.search(rf'{re.escape(key)} "([^"]+)"',s)
    return m.group(1) if m else None

def load_gtf(path):
    tx={}
    with open(path,encoding='utf-8') as f:
        for line in f:
            if not line.strip() or line.startswith('#'): continue
            p=line.rstrip('\n').split('\t')
            if len(p)<9 or p[2] != 'exon': continue
            tid=norm_id(attr(p[8],'transcript_id')); gid=norm_id(attr(p[8],'gene_id')); gname=attr(p[8],'gene_name')
            if tid is None: continue
            rec=tx.setdefault(tid,{'chrom':p[0],'strand':p[6],'gene_id':gid,'gene_name':gname,'exons':[],'inconsistent':False})
            if rec['chrom']!=p[0] or rec['strand']!=p[6]: rec['inconsistent']=True
            rec['exons'].append((int(p[3]),int(p[4])))
    for rec in tx.values():
        rec['exons']=sorted(rec['exons']); rec['starts']=[x[0] for x in rec['exons']]
    return tx

def in_exon(rec,pos):
    i=bisect_right(rec['starts'],pos)-1
    if i<0: return False
    s,e=rec['exons'][i]
    return s<=pos<=e

def make_burden(df, entities):
    d=df.copy()
    for c in ['coverage','modified_count','canonical_count','background_corrected_percent']:
        d[c]=pd.to_numeric(d[c], errors='coerce')
    d['weighted_corrected_sum']=d['background_corrected_percent']*d['coverage']
    out=(d.groupby(['sample','group']+entities,as_index=False)
           .agg(total_coverage=('coverage','sum'),total_modified_count=('modified_count','sum'),
                total_canonical_count=('canonical_count','sum'),n_sites=('site','nunique'),
                weighted_corrected_sum=('weighted_corrected_sum','sum')))
    out['raw_percent_modified']=100*out['total_modified_count']/out['total_coverage']
    out['weighted_corrected_percent']=out['weighted_corrected_sum']/out['total_coverage']
    return out

def main():
    ap=argparse.ArgumentParser(description='Final GTF exon validation of concordant transcript-site results.')
    ap.add_argument('--gtf', required=True)
    ap.add_argument('--indir', default='20_concordant_isoform_resolved_modification')
    ap.add_argument('--outdir', default='21_concordant_isoform_resolved_modification_GTF_validated')
    args=ap.parse_args()
    tx=load_gtf(args.gtf); print('GTF transcripts:',len(tx))
    indir=Path(args.indir); outdir=Path(args.outdir); outdir.mkdir(parents=True,exist_ok=True)
    summaries=[]
    for mod,fname in MOD_FILES.items():
        infile=indir/mod/fname
        if not infile.exists(): raise FileNotFoundError(infile)
        df=pd.read_csv(infile,sep='\t',low_memory=False)
        req={'sample','group','gene_id','transcript_id','site','chrom','start','end','strand','coverage','modified_count','canonical_count','background_corrected_percent'}
        miss=req-set(df.columns)
        if miss: raise ValueError(f'{infile} missing {sorted(miss)}')
        df['start']=pd.to_numeric(df['start'],errors='coerce'); df['transcript_key']=df['transcript_id'].map(norm_id)
        valid=[]; reasons=[]; gids=[]; gnames=[]
        for r in df.itertuples(index=False):
            rec=tx.get(r.transcript_key)
            if rec is None:
                valid.append(False); reasons.append('transcript_not_in_gtf'); gids.append(None); gnames.append(None); continue
            gids.append(rec['gene_id']); gnames.append(rec['gene_name'])
            if rec['inconsistent']:
                valid.append(False); reasons.append('gtf_transcript_locus_inconsistent')
            elif str(r.chrom)!=rec['chrom']:
                valid.append(False); reasons.append('chromosome_mismatch')
            elif str(r.strand)!=rec['strand']:
                valid.append(False); reasons.append('strand_mismatch')
            elif pd.isna(r.start) or not in_exon(rec,int(r.start)+1):
                valid.append(False); reasons.append('site_outside_transcript_exons')
            else:
                valid.append(True); reasons.append('valid')
        df['gtf_gene_id']=gids; df['gtf_gene_name']=gnames; df['locus_valid']=valid; df['locus_validation_reason']=reasons
        good=df[df.locus_valid].copy(); bad=df[~df.locus_valid].copy(); good['gene_id']=good['gtf_gene_id']
        moddir=outdir/mod; moddir.mkdir(parents=True,exist_ok=True)
        good.to_csv(moddir/fname,sep='\t',index=False)
        bad.to_csv(moddir/f'{mod}.invalid_transcript_site_pairs.tsv',sep='\t',index=False)
        make_burden(good,['gene_id','transcript_id']).to_csv(moddir/f'{mod}.transcript_burden_per_sample.tsv',sep='\t',index=False)
        make_burden(good,['gene_id']).to_csv(moddir/f'{mod}.gene_burden_per_sample.tsv',sep='\t',index=False)
        vc=df['locus_validation_reason'].value_counts(dropna=False)
        for reason,n in vc.items():
            summaries.append({'modification':mod,'reason':reason,'n_rows':int(n),'percent':100*int(n)/len(df) if len(df) else np.nan})
        print(f'{mod}: total={len(df):,}, valid={len(good):,}, invalid={len(bad):,}')
    pd.DataFrame(summaries).to_csv(outdir/'ALL_MODIFICATIONS_final_locus_validation_summary.tsv',sep='\t',index=False)

if __name__=='__main__':
    main()
