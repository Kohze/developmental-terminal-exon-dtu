import io,re,gzip,tarfile,requests,time,pathlib,collections,struct,hashlib
import pandas as pd,numpy as np
from concurrent.futures import ThreadPoolExecutor
P=pathlib.Path('analysis/tissue_switches')
raw=pd.read_table(P/'all_switches_dec01/expanded_confirmed_transcript_and_junction_switches.tsv.gz')
assert raw.junction_supported.all()
x=raw[raw.exact_exchange].copy()
print('catalogue contexts',raw.event.nunique(),'exact contexts',x.event.nunique(),flush=True)
pairs={}
for r in x.itertuples():
 ids=tuple(sorted([r.old,r.new]))
 k=(r.event,*ids)
 assign={r.old:r.old_route,r.new:r.new_route}
 assert k not in pairs or pairs[k][1]==assign
 pairs[k]=(r.gene,assign)
targets={t for _,a,b in pairs for t in (a,b)}
anno=collections.defaultdict(list)
with gzip.open(P/'heart_reference/gencode.vM21.primary_assembly.annotation.gtf.gz','rt') as f:
 for line in f:
  if line.startswith('#'):continue
  t=line.split('\t',8)
  if t[2]!='exon':continue
  tx=re.search(r'transcript_id "([^"]+)"',t[8])[1]
  if tx in targets:anno[tx].append((t[0],t[6],int(t[3])-1,int(t[4])))
assert set(anno)==targets
eligible=collections.defaultdict(list);cross=[]
for (event,a,b),(gene,routes) in pairs.items():
 exon=[]
 for tx in [a,b]:
  exons=sorted(anno[tx]);strand=exons[0][1];exon.append(exons[-1] if strand=='+' else exons[0])
 (ch,ss,x1,y1),(cc,tt,x2,y2)=exon
 assert (ch,ss)==(cc,tt)
 if ss=='+':split1,split2=x1,x2;end1,end2=y1,y2
 else:split1,split2=y1,y2;end1,end2=x1,x2
 if split1!=split2 or abs(end1-end2)<500:continue
 k=len(cross);id0,coords=event.split(':');l,lo,hi,r=map(int,coords.split('-'))
 edges=[f'{ch}_{p+1}_{q}_{ss}' for p,q in [(l,lo),(hi,r),(l,r)]]
 short,long=(end1,end2) if (end2-end1)*(1 if ss=='+' else -1)>0 else (end2,end1)
 predlong=routes[b if long==end2 else a]
 eligible[id0.split('.')[0]].append((k,gene,ss,split1,short,long,*edges,predlong))
 cross.append((k,gene,event,a,b,short,long,predlong))
print('pair_count',len(pairs),'eligible pairs/events/genes',len(cross),len(set(x[2] for x in cross)),len(set(x[1] for x in cross)),flush=True)
print('catalogue',[(k,g,sh,lo,route) for k,g,e,a,b,sh,lo,route in cross],flush=True)

import fsspec,pybigtools
from concurrent.futures import as_completed
regions={}
gene_ids=set()
for k,g,e,a,b,short,long,pred in cross:
 s=anno[a][0][1];ch=anno[a][0][0];split=next(z[3] for z in eligible[e.split(':')[0].split('.')[0]] if z[0]==k)
 spans=[sorted([split,short]),sorted([short,long])]
 spans=[(lo+min(75,(hi-lo)//10),hi-min(75,(hi-lo)//10)) for lo,hi in spans]
 regions[k]=[ch,s,*spans,set()]
 gene_ids.add(e.split(':')[0])
for line in gzip.open(P/'heart_reference/gencode.vM21.primary_assembly.annotation.gtf.gz','rt'):
 if '\texon\t' not in line:continue
 a=line.split('\t');ch=a[0];lo=int(a[3])-1;hi=int(a[4])
 for k,(chrom,s,common,extended,overlap) in regions.items():
  if ch==chrom and any(lo<end and start<hi for start,end in [common,extended]):
   gene=re.search('gene_name "([^"]+)"',a[8])[1]
   if gene!=cross[k][1]:overlap.add(gene)
print('overlap',[(cross[k][1],sorted(r[-1])) for k,r in regions.items() if r[-1]],flush=True)
d=P/'all_switches_dec01'
meta=pd.read_table(P/'mecp2_long_utr_tracks.tsv')
paths=pd.read_table(d/'rna_manifest.tsv')[['file_accession','relative_path']]
meta=meta.merge(paths,left_on='quant',right_on='file_accession',validate='one_to_one')
j=pd.concat([pd.read_table(d/n) for n in ('cassette_junction_specimens.tsv.gz','additional_complete_junction_specimens.tsv.gz')]).drop_duplicates()
j=j[j.event.isin([r[2] for r in cross])];assert not j.duplicated(['event','biosample']).any()
j=j.set_index(['event','biosample'])
def analyze(sample):
 counts=pd.read_table(sample.relative_path,usecols=['transcript_id','gene_id','TPM'],dtype={'gene_id':str,'transcript_id':str})
 counts=counts[counts.gene_id.isin(gene_ids)].set_index('transcript_id')
 total=counts.groupby('gene_id').TPM.sum()
 for attempt in range(3):
  try:
   rr=[]
   with fsspec.open(sample.url,'rb',block_size=32768,cache_type='blockcache').open() as remote, pybigtools.open(remote) as bw:
    for k,g,e,a,b,sh,lg,pred in cross:
     if (e,sample.biosample) not in j.index:continue
     ch,s,common,extended,overlap=regions[k]
     if overlap or ('minus strand' in sample.signal and s=='+'):continue
     jj=j.loc[e,sample.biosample]
     ct=jj.left_inclusion+jj.skipping;dt=jj.right_inclusion+jj.skipping
     if min(ct,dt)<1 or total[e.split(':')[0]]<=0:continue
     pair_sum=counts.loc[[a,b],'TPM'].sum()
     tx=next(t for t in (a,b) if pairs[(e,a,b)][1][t]==pred)
     expr=counts.loc[tx,'TPM'];tpm=total[e.split(':')[0]]
     cov=[np.abs(bw.values(ch,lo,hi,fillna=0.,exact=True)).mean() for lo,hi in (common,extended)]
     if cov[0]<=0:continue
     left=100*(jj.left_inclusion if pred=='include' else jj.skipping)/ct
     right=100*(jj.right_inclusion if pred=='include' else jj.skipping)/dt
     rr.append([k,g,sample.tissue,sample.age,sample.biosample,100*expr/tpm,100*expr/pair_sum if pair_sum>0 else np.nan,cov[1]/cov[0],left,right,min(ct,dt),tpm])
   return rr
  except Exception as exc:
   if attempt==2:raise
   time.sleep(attempt+1)
with ThreadPoolExecutor(max_workers=5) as pool:
 result=[];done=0
 for f in as_completed([pool.submit(analyze,r) for r in meta.itertuples()]):
  result.extend(f.result());done+=1
  if done%16==0:print('bulk complete',done,'/',len(meta),flush=True)
df=pd.DataFrame(result,columns='key gene tissue age specimen share pairshare end left right depth tpm'.split())
outdir=pathlib.Path(__file__).resolve().parents[1]/'source_data'
df.to_csv(outdir/'bulk_specimens.tsv.gz',sep='\t',index=False)
pd.DataFrame(cross,columns='id gene event transcript_A transcript_B proximal distal distal_route'.split()).to_csv(outdir/'configurations.tsv',sep='\t',index=False)
for filt in [False,True]:
 a=df[df.depth.ge(20)&df.tpm.ge(1)] if filt else df
 rows=[]
 for (k,g,t),z in a.groupby(['key','gene','tissue']):
  zz=z.groupby('age')
  means=zz[['share','pairshare','end','left','right']].mean()
  means=means[zz.size().eq(2)]
  for age,u in means.iterrows():
   if age+1 in means.index:
    vals=means.loc[age+1]-u
    rows.append([k,g,t,age,*vals])
 w=pd.DataFrame(rows,columns='k g t a share pair end left right'.split())
 if filt:w.to_csv(outdir/'adjacent_stage_changes.tsv',sep='\t',index=False)
 for (k,g),z in w.groupby(['k','g']):
  if len(z)<4:continue
  cor=z[['share','end','left','right','pair']].corr(method='spearman')
  print('BULK',filt,k,g,len(z),z.t.nunique(),cor.loc['share',['end','left','right']].round(3).tolist(),cor.loc['pair','end'].round(3),flush=True)

 if filt:
  import json
  from scipy.stats import rankdata
  rng=np.random.default_rng(20261207)
  for (k,g),z in w.groupby(['k','g']):
   n=z.t.nunique()
   if n<6:continue
   groups=[zz[['share','end','left','right']].to_numpy() for _,zz in z.groupby('t')]
   def cor(mat):
    if len(mat)<4 or np.ptp(mat[:,0])==0:return np.full(3,np.nan)
    r=rankdata(mat,axis=0);return np.corrcoef(r,rowvar=False)[0,1:]
   point=cor(np.concatenate(groups));boot=np.array([cor(np.concatenate([groups[i] for i in rng.integers(0,n,n)])) for j in range(2500)])
   loo=np.array([cor(np.concatenate(groups[:i]+groups[i+1:])) for i in range(n)])
   vals={'id':int(k),'gene':g,'intervals':len(z),'tissues':n,'rho':point.round(4).tolist(),'tissue_boot_low':np.nanpercentile(boot,2.5,axis=0).round(4).tolist(),'tissue_boot_hi':np.nanpercentile(boot,97.5,axis=0).round(4).tolist(),'leave_one_low':np.nanmin(loo,axis=0).round(4).tolist(),'leave_one_hi':np.nanmax(loo,axis=0).round(4).tolist(),'end_minus_left_interval':np.nanpercentile(boot[:,0]-boot[:,1],[2.5,97.5]).round(4).tolist(),'end_minus_right_interval':np.nanpercentile(boot[:,0]-boot[:,2],[2.5,97.5]).round(4).tolist()}
   print('COHORTDTU',json.dumps(vals),flush=True)
