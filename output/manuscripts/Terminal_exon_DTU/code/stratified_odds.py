import pandas as pd,numpy as np
from statsmodels.stats.contingency_tables import StratifiedTable
from pathlib import Path
import json
rows=json.loads('''[["ENCFF643TDK","ENCSR964OKW",13,37,11,44],["ENCFF495MGN","ENCSR734WEK",10,36,13,35],["ENCFF107OBP","ENCSR524XLA",17,50,20,43],["ENCFF757HQI","ENCSR524XLA",10,34,6,17],["ENCFF790IBF","ENCSR754VEZ",12,22,21,45],["ENCFF821NRP","ENCSR964OKW",16,46,12,32],["ENCFF428AJY","ENCSR214HSG",467,62,20,1],["ENCFF648REP","ENCSR214HSG",363,58,11,3],["ENCFF131HHK","ENCSR926OGQ",1221,211,308,72],["ENCFF764ZXE","ENCSR926OGQ",970,147,401,59],["ENCFF691USV","ENCSR754VEZ",5,18,5,13],["ENCFF690TKD","ENCSR734WEK",15,26,10,34]]''')
df=pd.DataFrame(rows,columns='file exp SI SS LI LS'.split())
df['tissue']=np.where(df.exp.isin(['ENCSR214HSG','ENCSR926OGQ']),'hippocampus','muscle')
df['OR']=(df.LI*df.SS)/(df.LS*df.SI)
print(df.round(3).to_string(index=False))
for k,ss in [('all',df),*list(df.groupby('tissue'))]:
 mats=[np.array([[r.LI,r.LS],[r.SI,r.SS]]) for r in ss.itertuples()]
 t=StratifiedTable(mats)
 print(k,ss[['SI','SS','LI','LS']].sum().tolist(),t.oddsratio_pooled,t.oddsratio_pooled_confint(),ss.OR.min(),ss.OR.max())
print('by experiment');print(df.groupby('exp')[['SI','SS','LI','LS']].sum().to_string())
