"""Recount both cassette choices, junction-flank sequences and ends in 12 ENCODE BAMs."""
import gzip
import struct
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from pathlib import Path
import pandas as pd

DIR=Path(__file__).resolve().parents[1]
SRC=DIR/'source_data'
ROOT=DIR.parents[2]
EDGES=[(92058070,92063336),(92063435,92064324),(92058070,92064324),
       (92055053,92055383),(92055502,92056268),(92055053,92056268)]

def flank_words():
    genome=ROOT/'analysis/tissue_switches/heart_reference/genome.fa'
    _,offset,width,stride=pd.read_table(str(genome)+'.fai',header=None,index_col=0).loc['chr5']
    def pos(k):return offset+k//width*stride+k%width
    with genome.open('rb') as f:
        def part(start,end):
            f.seek(pos(start))
            return b''.join(f.read(pos(end-1)-pos(start)+1).split()).decode().upper()
        return {edge:part(edge[0]-8,edge[0])+part(edge[1],edge[1]+8) for edge in EDGES}

def state(edges,first):
    a,b,c=EDGES[first:first+3]
    if a in edges and b in edges and c not in edges:return 'retained'
    if c in edges and a not in edges and b not in edges:return 'skipped'
    return 'unresolved'

@lru_cache(maxsize=1)
def coding_words():
    """Make the four start-through-stop strings from a complete, both-retained M21 model."""
    ref=ROOT/'analysis/tissue_switches/heart_reference'
    features={}
    with gzip.open(ref/'gencode.vM21.primary_assembly.annotation.gtf.gz','rt') as f:
        for line in f:
            if 'ENSMUST00000164378.7' not in line:continue
            c=line.split('\t')
            features.setdefault(c[2],[]).append((int(c[3]),int(c[4])))
    genome=ref/'genome.fa'
    _,offset,width,stride=pd.read_table(str(genome)+'.fai',header=None,index_col=0).loc['chr5']
    def pos(k):return offset+k//width*stride+k%width
    seqs={}
    with genome.open('rb') as f:
        for a,b in features['exon']:
            f.seek(pos(a-1))
            seqs[a,b]=b''.join(f.read(pos(b-1)-pos(a-1)+1).split()).upper()
    complement=bytes.maketrans(b'ACGT',b'TGCA')
    candidates={}
    for cas in ['retained','skipped']:
        for second in ['retained','skipped']:
            exons=sorted(seqs,reverse=True)
            for variable,loc in [(cas,(92063337,92063435)),(second,(92055384,92055502))]:
                if variable=='skipped':exons.remove(loc)
            coords=[k for a,b in exons for k in range(b,a-1,-1)]
            rna=b''.join(seqs[e].translate(complement)[::-1] for e in exons)
            start=coords.index(max(b for _,b in features['start_codon']))
            stop=next(i for i in range(start,len(rna)-2,3) if rna[i:i+3] in [b'TAA',b'TAG',b'TGA'])
            assert rna[start:start+3]==b'ATG'
            word=rna[start:stop+3]
            assert len(word)//3-1=={('retained','retained'):482,('skipped','retained'):449,('retained','skipped'):382,('skipped','skipped'):349}[cas,second]
            candidates[cas,second]=word.translate(complement)[::-1]
    return candidates

def scan(path):
    words=flank_words()
    rows=[]; total=0
    with gzip.open(path,'rb') as f:
        def integer():return struct.unpack('<i',f.read(4))[0]
        assert f.read(4)==b'BAM\x01'
        f.read(integer()); refs=[]
        for _ in range(integer()):
            refs.append(f.read(integer())[:-1].decode()); integer()
        chr5=refs.index('chr5')
        while raw:=f.read(4):
            row=f.read(struct.unpack('<i',raw)[0]); total+=1
            ref,pos,bmn,flag,qlen=struct.unpack_from('<iiIIi',row)
            if ref!=chr5 or not 91550000<=pos<92055053 or (flag>>16)&3844 or (bmn>>8)&255<30:continue
            cnt=flag&65535;name_len=bmn&255
            cigar=struct.unpack_from('<'+'I'*cnt,row,32+name_len)
            cursor=pos;q=0; observed=set(); exact=set(); all_gaps=set()
            seq=32+name_len+cnt*4
            def base(i):return '=ACMGRSVTWYHKDBN'[(row[seq+i//2]>>(0 if i%2 else 4))&15]
            for i,v in enumerate(cigar):
                op=v&15;size=v>>4
                if op==3:
                    edge=(cursor,cursor+size);all_gaps.add(edge)
                    if edge in words and i and i+1<cnt and (cigar[i-1]&15) in (0,7,8) and (cigar[i+1]&15) in (0,7,8) and min(cigar[i-1]>>4,cigar[i+1]>>4)>=8:
                        observed.add(edge)
                        if ''.join(base(j) for j in range(q-8,q+8))==words[edge]:exact.add(edge)
                if op in (0,2,3,7,8):cursor+=size
                if op in (0,1,4,7,8):q+=size
            if state(observed,3)=='unresolved':continue
            if min(all_gaps)[0]!=92055053:continue
            cas,second=state(observed,0),state(observed,3)
            word=coding_words().get((cas,second))
            exact_cds=word is not None and word in ''.join(base(i) for i in range(qlen)).encode()
            rows.append([path.stem,row[32:31+name_len].decode(),pos,cursor,cas,second,
                         state(exact,0)==cas and cas!='unresolved',state(exact,3)==second,exact_cds])
    return path.stem,total,rows

def main():
    manifest=pd.read_table(SRC/'encode_bam_manifest.tsv').set_index('file')
    paths=[p for d in ['fn1_long_read_bams','tjp2_long_reads'] for p in (ROOT/'analysis_cache'/d).glob('*.bam')]
    assert {p.stem for p in paths}==set(manifest.index)
    rows=[]
    with ProcessPoolExecutor(4) as pool:
        for file,total,subset in pool.map(scan,paths):
            assert total==manifest.loc[file,'records']
            rows.extend(subset)
    df=pd.DataFrame(rows,columns='file read end0 start0 exon99 exon119 exact99 exact119 exact_cds'.split())
    assert df.read.is_unique
    atlas=pd.read_table(SRC/'g3bp2_polyasite_clusters.tsv').set_index('cluster')
    df['region']='other'
    for label,rep in [('proximal',92054499),('middle',92053714),('distal',92052159)]:
        r=atlas.loc[f'chr5:{rep}:-']
        df.loc[df.end0.between(r.start,r.stop-1),'region']=label
    df=df.merge(pd.read_table(SRC/'G3bp2_by_file.tsv')[['file','experiment','tissue']],on='file',validate='many_to_one')
    df.to_csv(SRC/'two_exon_encode_reads.tsv.gz',sep='\t',index=False)
    df.groupby(['tissue','experiment','file','region','exon99','exon119','exact99','exact119','exact_cds']).size().rename('reads').to_csv(SRC/'two_exon_encode_counts.tsv',sep='\t')
if __name__=='__main__':main()
