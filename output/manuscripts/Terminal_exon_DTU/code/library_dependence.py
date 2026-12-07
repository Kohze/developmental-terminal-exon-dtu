"""Separate library composition, within-library association, and experiment sensitivity at G3bp2."""
from pathlib import Path
import numpy as np
import pandas as pd
from statsmodels.stats.contingency_tables import StratifiedTable
src=Path(__file__).resolve().parents[1]/'source_data'
d=pd.read_table(src/'encode_phased_reads.tsv');d=d[(d['filter']=='all')&(d.gene=='G3bp2')]
p=d.pivot_table(index=['file','experiment'],columns=['terminal','route'],values='reads',aggfunc='sum')
p=p[[('short','include'),('short','skip'),('long','include'),('long','skip')]];p.columns=['SI','SS','LI','LS'];p=p.reset_index();assert len(p)==12 and p[['SI','SS','LI','LS']].min().min()>0
p['experiment']=p.experiment.str.strip('/').str.split('/').str[-1]
p['tissue']=np.where(p.experiment.isin(['ENCSR214HSG','ENCSR926OGQ']),'hippocampus','muscle')
p['proximal_pct']=100*p.SI/(p.SI+p.SS);p['distal_pct']=100*p.LI/(p.LI+p.LS)
p['distal_minus_proximal_pp']=p.distal_pct-p.proximal_pct
p['OR']=p.LI*p.SS/(p.LS*p.SI)
p.to_csv(src/'G3bp2_by_file.tsv',sep='\t',index=False)
rows=[]
for label,sub in [('all',p),*p.groupby('tissue'),*[('omit '+e,p[p.experiment!=e]) for e in p.experiment.unique()]]:
    t=StratifiedTable([[[r.LI,r.LS],[r.SI,r.SS]] for r in sub.itertuples()])
    lo,hi=t.oddsratio_pooled_confint()
    s=sub[['SI','SS','LI','LS']].sum()
    rows.append([label,len(sub),sub.experiment.nunique(),int(s.sum()),s.LI*s.SS/(s.LS*s.SI),t.oddsratio_pooled,lo,hi])
z=pd.DataFrame(rows,columns='subset files experiments reads pooled_OR file_stratified_OR lower upper'.split())
z.to_csv(src/'G3bp2_stratified_sensitivity.tsv',sep='\t',index=False)
print(z.round(3).to_string(index=False))
print(p.groupby('tissue')[['SI','SS','LI','LS']].sum())
