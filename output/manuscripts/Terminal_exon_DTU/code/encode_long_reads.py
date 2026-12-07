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

from bisect import bisect_left,bisect_right
from concurrent.futures import as_completed
catalog={}
for row in eligible.values():
 for z in row:
  k,g,s,bound,short,long,left,right,skip,pred=z
  ch=left.split('_')[0]
  def edge(x):
   chrom,a,b,ss=x.split('_');return int(a)-1,int(b)
  le,ri,sk=map(edge,(left,right,skip));catalog.setdefault(ch,[]).append((k,g,s,bound,short,long,le,ri,sk,pred))
paths=list(pathlib.Path('analysis_cache/fn1_long_read_bams').glob('*.bam'))+list(pathlib.Path('analysis_cache/tjp2_long_reads').glob('*.bam'))
assert len(paths)==len(set(f.name for f in paths))==12
def bam(f):
 key=f.stem
 resp=requests.get('https://www.encodeproject.org/files/'+key+'/?format=json',timeout=40);resp.raise_for_status();meta=resp.json()
 with f.open('rb') as raw:
  digest=hashlib.file_digest(raw,'md5').hexdigest()
 assert f.stat().st_size==meta['file_size'] and digest==meta['md5sum']
 counts=collections.Counter();seen={};tail_ct=0
 with gzip.open(f,'rb') as stream:
  U=lambda:struct.unpack('<i',stream.read(4))[0]
  assert stream.read(4)==b'BAM\x01';header=stream.read(U());refs=[]
  for _ in range(U()):refs.append(stream.read(U())[:-1].decode());U()
  nreads=0;selected=0
  while data:=stream.read(4):
   size=struct.unpack('<i',data)[0];row=stream.read(size);assert len(row)==size
   ref,pos,bmn,fn,sl,_,_,_=struct.unpack_from('<iiIIiiii',row)
   flag,nc=fn>>16,fn&65535;mq=(bmn>>8)&255;nname=bmn&255;nreads+=1
   if ref<0 or flag&3844 or mq<30 or refs[ref] not in catalog:continue
   cand=[z for z in catalog[refs[ref]] if pos<=z[8][0] and z[8][0]-pos<2000000]
   if not cand:continue
   begin=pos;cigar=struct.unpack_from('<'+'I'*nc,row,32+nname)
   span=sum(v>>4 for v in cigar if (v&15) in (0,2,3,7,8));end=pos+span
   cand=[z for z in cand if end>=z[8][1]]
   if not cand:continue
   intr=[];ok=set()
   for i,v in enumerate(cigar):
    op=v&15;n=v>>4
    if op==3:
     intr.append((pos,pos+n))
     if i and i+1<nc and (cigar[i-1]&15) in (0,7,8) and (cigar[i+1]&15) in (0,7,8) and min(cigar[i-1]>>4,cigar[i+1]>>4)>=8:ok.add((pos,pos+n))
    if op in (0,2,3,7,8):pos+=n
   assert pos==end
   name=row[32:32+nname-1].decode()
   seq0=32+nname+4*nc
   for k,g,ss,bound,short,long,le,ri,sk,pred in cand:
    route='skip' if sk in ok and le not in ok and ri not in ok else ('include' if le in ok and ri in ok and sk not in ok else '')
    if not route:continue
    ireg=(intr[-1][1] if ss=='+' else intr[0][0])
    if ireg!=bound:continue
    side=end if ss=='+' else begin
    terminal='short' if abs(side-short)<=50 else ('long' if abs(side-long)<=50 else None)
    if not terminal:continue
    qop=cigar[-1] if ss=='+' else cigar[0]
    clip=qop>>4 if qop&15==4 else 0
    qpositions=range(sl-clip,min(sl-clip+10,sl)) if ss=='+' else range(max(0,clip-10),clip)
    code=1 if ss=='+' else 8
    tail=clip>=10 and sum(((row[seq0+i//2]>>(4 if i%2==0 else 0))&15)==code for i in qpositions)>=8
    group=(k,name)
    assert group not in seen;seen[group]=True
    counts[k,route,terminal,'all']+=1
    if tail:counts[k,route,terminal,'tail']+=1
 print('BAM',key,meta.get('dataset'),nreads,digest,sorted(counts.items()),flush=True)
 return key,meta.get('dataset'),nreads,digest,counts
with ThreadPoolExecutor(4) as pool:
 libraries=list(pool.map(bam,paths))
c=sum((v[-1] for v in libraries),collections.Counter())
outdir=pathlib.Path(__file__).resolve().parents[1]/'source_data'
pd.DataFrame([row[:4] for row in libraries],columns=['file','experiment','records','md5']).to_csv(outdir/'encode_bam_manifest.tsv',sep='\t',index=False)
table=[[file,experiment,k,cross[k][1],route,term,filter_name,n] for file,experiment,_,_,obs in libraries for (k,route,term,filter_name),n in obs.items()]
pd.DataFrame(table,columns='file experiment configuration gene route terminal filter reads'.split()).to_csv(outdir/'encode_phased_reads.tsv',sep='\t',index=False)
print('TOTAL BAM',sorted(c.items()),flush=True)
