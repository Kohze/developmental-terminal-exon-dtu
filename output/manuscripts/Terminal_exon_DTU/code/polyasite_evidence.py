"""Compare both mouse PolyASite atlases with terminal windows and independently phased molecules."""
from pathlib import Path
import gzip
import re
import hashlib
import requests
import pandas as pd
import numpy as np
src=Path(__file__).resolve().parents[1]/'source_data'
cache=Path('analysis_cache/splice_followup_20261207/literature');cache.mkdir(parents=True,exist_ok=True)
cfg=pd.read_table(src/'configurations.tsv');m=pd.read_table(src/'g3bp2_alignment_ends.tsv.gz')
annot=Path('analysis/tissue_switches/heart_reference/gencode.vM21.primary_assembly.annotation.gtf.gz')
tx=set(cfg.transcript_A);where={};all_clusters=[];matches=[];file_rows=[];sources=[]
with gzip.open(annot,'rt') as f:
    for l in f:
        if '\ttranscript\t' not in l:continue
        tid=re.search(r'transcript_id "([^"]+)',l)[1]
        if tid in tx:
            v=l.split('\t');where[tid]=(v[0].removeprefix('chr'),v[6])
assert set(where)==tx
for version,assembly in [('2.0','GRCm38.96'),('3.0','GRCm38.GENCODE_M25')]:
    name=f'atlas.clusters.{version}.{assembly}.bed.gz';f=cache/name
    url=f'https://polyasite.unibas.ch/download/atlas/{version}/{assembly}/{name}'
    if not f.exists():
        r=requests.get(url,timeout=60);r.raise_for_status()
        assert r.content[:2]==b'\x1f\x8b';f.write_bytes(r.content)
    with f.open('rb') as raw:sha=hashlib.file_digest(raw,'sha256').hexdigest()
    d=pd.read_table(f,names='chrom start stop id abundance strand support protocols auxiliary class_ motifs'.split(),dtype={'chrom':str},keep_default_na=False)
    sources.append([version,url,sha,len(d)])
    d['chrom']=d.chrom.str.removeprefix('chr')
    d['rep_base0']=d.id.str.split(':').str[-2].astype(int)-1
    assert (d.rep_base0.ge(d.start)&d.rep_base0.lt(d.stop)).all()
    for r in cfg.itertuples():
        chrom,strand=where[r.transcript_A];z=d[d.chrom.eq(chrom)&d.strand.eq(strand)]
        for label,boundary in [('proximal',r.proximal),('distal',r.distal)]:
            lastbase=boundary-int(strand=='+')
            gap=np.maximum(0,np.maximum(z.start-lastbase,lastbase-z.stop+1))
            candidates=z[gap.eq(gap.min())].copy()
            candidates['dist_rep']=(candidates.rep_base0-lastbase).abs()
            nearest=candidates.sort_values(['dist_rep','id']).iloc[0]
            matches.append([version,r.id,r.gene,label,boundary,strand,nearest.id,int(gap.min()),int(nearest.dist_rep),nearest.protocols,nearest.abundance,nearest.motifs])
    z=d[d.chrom.eq('5')&d.strand.eq('-')&d.start.lt(92055053)&d.stop.gt(92051500)]
    for cl in z.itertuples():
        reads=m[m.end_3prime.between(cl.start,cl.stop-1)]
        for file in sorted(m.file.unique()):
            obs=reads[reads.file==file]
            file_rows.append([version,cl.id,file,int(obs.route.eq('include').sum()),int(obs.route.eq('skip').sum())])
        by=reads.groupby(['file','route']).size().unstack(fill_value=0).reindex(columns=['include','skip'],fill_value=0)
        all_clusters.append([version,cl.id,cl.start,cl.stop,cl.rep_base0,cl.protocols,cl.auxiliary,cl.abundance,cl.motifs,len(reads),int(reads.route.eq('include').sum()),int(reads.route.eq('skip').sum()),int(by.min(axis=1).gt(0).sum())])
put=lambda name,rows,cols:pd.DataFrame(rows,columns=cols.split()).to_csv(src/name,sep='\t',index=False)
put('polyasite_sources.tsv',sources,'version url sha256 clusters')
put('polyasite_model_ends.tsv',matches,'version configuration gene end M21_boundary strand cluster interval_distance rep_distance protocols atlas_abundance motifs')
put('g3bp2_polyasite_clusters.tsv',all_clusters,'version cluster start stop rep_base0 protocols auxiliary atlas_abundance motifs reads include skip both_files')
put('g3bp2_polyasite_by_file.tsv',file_rows,'version cluster file include skip')
print(pd.read_table(src/'g3bp2_polyasite_clusters.tsv').query('reads>=250').to_string(index=False))
z=pd.read_table(src/'polyasite_model_ends.tsv')
print(z.groupby('version').interval_distance.apply(lambda v:sum(v<=50)))
