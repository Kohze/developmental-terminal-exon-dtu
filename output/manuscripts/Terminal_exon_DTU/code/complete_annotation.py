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

# Secondary loci first identified in the separate time-staggered screen.
old=pd.read_table(P/'daily_staggered_transcript_end_features.tsv').query('nested_500').drop_duplicates('event')
for r in old.itertuples():
 if r.event in {p[2] for p in cross}: continue
 k=len(cross);id0,coords=r.event.split(':');l,lo,hi,rr=map(int,coords.split('-'));ss=r.strand;ch=r.chrom
 short,long=(r.old_3prime_boundary,r.new_3prime_boundary) if r.new_terminal_extension>0 else (r.new_3prime_boundary,r.old_3prime_boundary)
 pred=r.new_route if r.new_terminal_extension>0 else ('skip' if r.new_route=='include' else 'include')
 split1=r.common_start if ss=='+' else r.common_end
 edges=[f'{ch}_{p+1}_{q}_{ss}' for p,q in [(l,lo),(hi,rr),(l,rr)]]
 eligible[id0.split('.')[0]].append((k,r.gene,ss,split1,short,long,*edges,pred))
 cross.append((k,r.gene,r.event,r.old,r.new,short,long,pred))
print('secondary',[(k,g) for k,g,*_ in cross if k>=17],flush=True)

models=collections.defaultdict(lambda: collections.defaultdict(list))
for line in gzip.open(P/'heart_reference/gencode.vM21.primary_assembly.annotation.gtf.gz','rt'):
 if '\texon\t' not in line:continue
 a=line.split('\t');gid=re.search(r'gene_id "([^".]+)',a[8])[1]
 if gid not in eligible:continue
 tx=re.search(r'transcript_id "([^"]+)',a[8])[1]
 models[gid][tx].append((int(a[3])-1,int(a[4])))
rows=[]
for gid,events in eligible.items():
 for k,g,ss,bound,short,long,le,ri,sk,pred in events:
  def edge(s):
   _,a,b,_=s.split('_');return int(a)-1,int(b)
  for tx,es in models[gid].items():
   es=sorted(es);junctions={(a[1],b[0]) for a,b in zip(es,es[1:])}
   if edge(sk) in junctions:route='skip'
   elif edge(le) in junctions and edge(ri) in junctions:route='include'
   else:continue
   common,end=(es[-1][0],es[-1][1]) if ss=='+' else (es[0][1],es[0][0])
   if common!=bound:continue
   for radius in (0,50,100):
    terminal='short' if abs(short-end)<=radius else ('long' if abs(long-end)<=radius else '')
    if terminal:rows.append([k,g,tx,route,terminal,radius,end])
out=pathlib.Path(__file__).resolve().parents[1]/'source_data'
pd.DataFrame(rows,columns='configuration gene transcript route terminal radius end'.split()).to_csv(out/'all_annotated_combinations.tsv',sep='\t',index=False)
