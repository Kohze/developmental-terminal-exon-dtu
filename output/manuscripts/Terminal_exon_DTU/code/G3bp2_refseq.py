"""Cross-reference annotated mouse RNAs with exact internal and terminal features."""
from pathlib import Path
import pandas as pd,requests,xml.etree.ElementTree as ET,time
p=Path('analysis/tissue_switches')
out=Path(__file__).resolve().parents[1]/'source_data'
cache=Path('analysis_cache/splice_followup_20261207/literature');cache.mkdir(exist_ok=True)
file=cache/'G3bp2_refseq.xml'
if not file.exists():
    api='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
    q='G3bp2[Gene Name] AND "Mus musculus"[Organism] AND srcdb_refseq[PROP] AND (biomol_mrna[PROP] OR biomol_ncrna[PROP])'
    res=requests.get(api+'esearch.fcgi',params={'db':'nuccore','term':q,'retmode':'json','retmax':150},timeout=30);res.raise_for_status()
    hits=res.json()['esearchresult'];assert int(hits['count'])==len(hits['idlist'])
    time.sleep(.4);r=requests.get(api+'efetch.fcgi',params={'db':'nuccore','id':','.join(hits['idlist']),'rettype':'gb','retmode':'xml'},timeout=45);r.raise_for_status();file.write_bytes(r.content)
genome=p/'heart_reference/genome.fa';idx=pd.read_table(str(genome)+'.fai',header=None,index_col=0)
_,off,w,step=map(int,idx.loc['chr5']);pos=lambda x:off+x//w*step+x%w
def dna(lo,hi):
    with genome.open('rb') as f:f.seek(pos(lo));seq=b''.join(f.read(pos(hi)-pos(lo)).split()).decode().upper()
    assert len(seq)==hi-lo
    return seq
def rev(s):return s.translate(str.maketrans('ACGT','TGCA'))[::-1]
l,lo,hi,r=92058070,92063336,92063435,92064324
edges=[rev(dna(a-15,a)+dna(b,b+15)) for a,b in [(l,lo),(hi,r),(l,r)]]
bound=92055053
terminal_ref=rev(dna(bound-12500,bound));prefix=terminal_ref[:40];rows=[]
for rec in ET.parse(file).findall('GBSeq'):
    acc=rec.findtext('GBSeq_accession-version');s=rec.findtext('GBSeq_sequence').upper()
    A,B,S=[e in s for e in edges]
    route='include' if A and B and not S else ('skip' if S and not A and not B else 'other')
    anchor=s.count(prefix)==1
    end=None;tail=None
    if anchor:
        txend=s[s.index(prefix):]
        for clip in range(0, min(30,len(txend)-40)+1):
            if clip and txend[-clip:]!='A'*clip:break
            subseq=txend[:-clip] if clip else txend
            last=subseq[-40:];hits=terminal_ref.count(last)
            if hits==1:
                position=terminal_ref.find(last)+40
                if abs(position-len(subseq))<=5:end=bound-position;tail=clip;break
    label='proximal' if end is not None and abs(end-92054499)<=50 else ('distal' if end is not None and abs(end-92052163)<=50 else 'other')
    rows.append([acc,route,anchor,end,label,tail])
d=pd.DataFrame(rows,columns=['accession','route','shared_boundary','terminal_mm10','terminal_class','terminal_A_trim'])
d.to_csv(out/'G3bp2_refseq_ends.tsv',sep='\t',index=False)
print(d.to_string(index=False))

