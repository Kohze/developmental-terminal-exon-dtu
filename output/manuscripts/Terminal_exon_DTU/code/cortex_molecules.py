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
base='https://data.nemoarchive.org/biccn/grant/rf1_tilgner/tilgner/transcriptome/scell/oxford_nanopore/mouse/processed/other/'
genes=re.compile(b'\t(?:'+b'|'.join(t.encode() for t in eligible)+rb')(?:\.\d+)?\t')
def library(sample):
 age,mouse=sample;name=age+'_SC_'+mouse+'_VIS_AllInfo.tsv'
 for att in range(4):
  try:
   u=base+name+'.tar'
   with requests.get(u,stream=True,timeout=(25,100)) as response:
    response.raise_for_status()
    with tarfile.open(fileobj=response.raw,mode='r|') as tar:
     tally=collections.defaultdict(set);seen_reads=set();all_reads=0;matched=0
     for m in tar:
      if not m.isfile():continue
      assert m.name.endswith(name+'.gz')
      with gzip.GzipFile(fileobj=tar.extractfile(m)) as f:
       tail=b''
       while buf:=f.read(4<<20):
        buf=tail+buf;stop=buf.rfind(b'\n');tail=buf[stop+1:];buf=buf[:stop+1];all_reads+=buf.count(b'\n')
        for mt in genes.finditer(buf):
         start=buf.rfind(b'\n',0,mt.start())+1;end=buf.find(b'\n',mt.end())
         read,gid,cluster,barcode,umi,chain,tss,pas,exons=buf[start:end].decode().split('\t');matched+=1
         assert read not in seen_reads;seen_reads.add(read)
         wh,who,region,_,cell,_=cluster.split('::');assert (wh,who,region)==(age,mouse,'VisCortex')
         introns=set(chain.split(';%;')); ex=exons.split(';%;')
         if not ex[-1] or len(ex)<2:continue
         try:
          ends=[i.rsplit('_',3) for i in ex if i]
          assert all(len(z)==4 for z in ends)
         except Exception:continue
         for k,g,ss,bound,short,long,left,right,skip,pred in eligible[gid.split('.')[0]]:
          if skip in introns and (left in introns or right in introns):continue
          route='skip' if skip in introns else ('include' if left in introns and right in introns else None)
          if not route:continue
          ch=left.split('_')[0]
          terminal=max(ends,key=lambda e:int(e[2])) if ss=='+' else min(ends,key=lambda e:int(e[1]))
          if terminal[0]!=ch or terminal[3]!=ss:continue
          lo,hi=int(terminal[1])-1,int(terminal[2])
          if (lo if ss=='+' else hi)!=bound:continue
          pos=hi if ss=='+' else lo
          for radius in (50,100):
           label='long' if abs(pos-long)<=radius else ('short' if abs(pos-short)<=radius else 'other')
           if label=='other':continue
           for stringent in (0,1):
            if stringent:
             fields=pas.rsplit('_',3)
             if len(fields)!=4 or fields[0]!=ch or fields[3]!=ss or not (int(fields[1])-1-radius<=pos<=int(fields[2])+radius):continue
            tally[k,radius,stringent,cell,barcode,umi].add((route,label))
       assert not tail
   counts=collections.Counter();amb=0
   for (k,radius,s,cell,barcode,umi),v in tally.items():
    if len(v)==1:
     route,label=next(iter(v));counts[k,radius,s,route,label]+=1
    else:amb+=1
   print('LIB',age,mouse,all_reads,matched,'ambiguous_total_across_filters',amb,'strict50',[(k,rt,lb,n) for (k,rr,st,rt,lb),n in sorted(counts.items()) if rr==50 and st==1],flush=True)
   return sample,counts
  except Exception as exc:
   print('file exception',age,mouse,repr(exc)[:240],flush=True)
   if att==3:raise
   time.sleep(2**att)
samples=[(age,mouse) for age,mice in [('P14',['M5','M6']),('P21',['M1','M5']),('P28',['M1','M2']),('P56',['M8','M9'])] for mouse in mice]
with ThreadPoolExecutor(max_workers=3) as pool:out=list(pool.map(library,samples))
table=[[age,mouse,k,cross[k][1],rad,st,rt,label,n] for (age,mouse),obs in out for (k,rad,st,rt,label),n in obs.items()]
pd.DataFrame(table,columns='age specimen configuration gene radius PAS_required route terminal molecules'.split()).to_csv(pathlib.Path(__file__).resolve().parents[1]/'source_data'/'visual_cortex_molecules.tsv',sep='\t',index=False)
for k,g,e,a,b,short,long,pred in cross:
 for radius,s in [(50,1),(100,1),(50,0)]:
  cells=[];reps=[]
  for sample,c in out:
   z=[c[k,radius,s,rt,lb] for rt,lb in [('include','short'),('skip','short'),('include','long'),('skip','long')]]
   cells.append(z);reps.append(sum(n for i,n in enumerate(z) if i in ([0,3] if pred=='include' else [1,2]))>0)
  tot=np.sum(cells,axis=0); print('SUM',k,g,radius,s,pred,tot.tolist(),'cross_samples',sum(reps),flush=True)
