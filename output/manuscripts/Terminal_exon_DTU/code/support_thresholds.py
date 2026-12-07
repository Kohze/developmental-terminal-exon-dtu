"""Vary within-file support for all four splice-route / terminal-alignment combinations."""
from pathlib import Path
import pandas as pd
src=Path(__file__).resolve().parents[1]/'source_data'
d=pd.read_table(src/'encode_phased_reads.tsv');d=d[(d['filter']=='all')&(d.configuration<17)]
conf=pd.read_table(src/'configurations.tsv').query('id<17').set_index('id')
files=pd.read_table(src/'encode_bam_manifest.tsv').file
idx=pd.MultiIndex.from_product([conf.index,files],names=['configuration','file'])
p=d.pivot_table(index=['configuration','file'],columns=['terminal','route'],values='reads',aggfunc='sum',fill_value=0).reindex(idx,fill_value=0)
assert p.shape==(17*12,4)
rows=[];summary=[]
for n in (1,2,3,5,10,20):
    grouped=p.groupby(level=0).sum().min(axis=1).ge(n)
    perfile=p.min(axis=1).ge(n).groupby(level=0).sum()
    for k in conf.index:rows.append([k,conf.loc[k,'gene'],n,int(grouped.loc[k]),int(perfile.loc[k])])
    summary.append([n,int(grouped.sum()),int((perfile>=1).sum()),int((perfile>=2).sum()),int((perfile==12).sum())])
out=pd.DataFrame(rows,columns='configuration gene min_reads pooled_four files_with_four'.split());out.to_csv(src/'phased_support_by_configuration.tsv',sep='\t',index=False)
u=pd.DataFrame(summary,columns='min_reads pooled_four one_file_four two_files_four twelve_files_four'.split());u.to_csv(src/'phased_support_summary.tsv',sep='\t',index=False);print(u.to_string(index=False))
print(out[out.files_with_four>0].pivot(index='gene',columns='min_reads',values='files_with_four'))
ann=pd.read_table(src/'all_annotated_combinations.tsv');obs=d.groupby(['configuration','terminal','route']).reads.sum().reset_index()
rows=[]
for radius in (0,50,100):
    a=ann[ann.radius==radius][['configuration','terminal','route']].drop_duplicates()
    tab=obs.merge(a.assign(annotated=True),how='left');absent=tab[tab.annotated.isna()]
    rows.append([radius,len(tab),len(absent),absent.configuration.nunique(),int(absent.reads.sum())])
out=pd.DataFrame(rows,columns='radius observed_combinations absent_combinations affected_configurations absent_reads'.split());out.to_csv(src/'annotation_tolerance.tsv',sep='\t',index=False);print(out.to_string(index=False))
