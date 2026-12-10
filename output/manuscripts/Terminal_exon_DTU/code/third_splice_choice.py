"""Test the fetal six-base acceptor against independent mouse long-read files."""
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import gzip
import struct
import pandas as pd

from two_exon_reads import EDGES, ROOT, SRC, coding_words, state
from fetal_cds_transfer import reverse

ACCEPTORS=[(92065854,92066491),(92065848,92066491)]


@lru_cache(maxsize=1)
def models():
    genome=ROOT/"analysis/tissue_switches/heart_reference/genome.fa"
    _,off,width,stride=pd.read_table(str(genome)+".fai",header=None,index_col=0).loc["chr5"]
    def pos(k):return off+k//width*stride+k%width
    with genome.open("rb") as f:
        def part(a,b):
            f.seek(pos(a));return b"".join(f.read(pos(b-1)-pos(a)+1).split()).upper()
        signatures=[part(a-15,a)+part(b,b+15) for a,b in ACCEPTORS]
    original=coding_words()
    words={}
    for (first,second),seq in original.items():
        assert seq.count(signatures[0])==1
        x=seq.index(signatures[0])+15
        shortened=seq[:x-6]+seq[x:]
        assert signatures[1] in shortened and len(shortened)%3==0
        words[first,second,"reference"]=seq
        words[first,second,"alternative"]=shortened
    return words,signatures


def scan(path):
    words,_=models()
    rows=[];total=0
    with gzip.open(path,"rb") as f:
        def integer():return struct.unpack("<i",f.read(4))[0]
        assert f.read(4)==b"BAM\x01"
        f.read(integer());refs=[]
        for _ in range(integer()):
            refs.append(f.read(integer())[:-1].decode());integer()
        chr5=refs.index("chr5")
        while raw:=f.read(4):
            row=f.read(struct.unpack("<i",raw)[0]);total+=1
            ref,start,bmn,flag,n=struct.unpack_from("<iiIIi",row)
            if ref!=chr5 or not 91550000<=start<92055053 or (flag>>16)&3844 or (bmn>>8)&255<30:continue
            count=flag&65535;name_len=bmn&255
            cigar=struct.unpack_from("<"+"I"*count,row,32+name_len)
            pos=start;gaps=[];edges=set()
            for i,v in enumerate(cigar):
                op=v&15;size=v>>4
                if op==3:
                    gap=(pos,pos+size);gaps.append(gap)
                    if 0<i<count-1 and (cigar[i-1]&15) in [0,7,8] and (cigar[i+1]&15) in [0,7,8] and min(cigar[i-1]>>4,cigar[i+1]>>4)>=8:edges.add(gap)
                if op in [0,2,3,7,8]:pos+=size
            if not gaps or gaps[0][0]!=92055053:continue
            first,second=state(edges,0),state(edges,3)
            if "unresolved" in [first,second]:continue
            hits=[lab for lab,gap in zip(["reference","alternative"],ACCEPTORS) if gap in edges]
            if len(hits)!=1:continue
            acc=hits[0];w=words[first,second,acc]
            offset=32+name_len+count*4
            seq=bytes(b"=ACMGRSVTWYHKDBN"[(row[offset+j//2]>>(0 if j%2 else 4))&15] for j in range(n))
            rows.append([path.stem,row[32:31+name_len].decode(),start,first,second,acc,len(w)//3-1,w in seq])
    return total,rows


def run():
    manifest=pd.read_table(SRC/"encode_bam_manifest.tsv").set_index("file")
    paths=sorted(p for d in ["fn1_long_read_bams","tjp2_long_reads"] for p in (ROOT/"analysis_cache"/d).glob("*.bam"))
    assert {p.stem for p in paths}==set(manifest.index)
    all_rows=[]
    with ProcessPoolExecutor(4) as pool:
        for p,(total,rows) in zip(paths,pool.map(scan,paths)):
            assert manifest.loc[p.stem,"records"]==total
            all_rows.extend(rows)
    df=pd.DataFrame(all_rows,columns="file read end0 exon99 exon119 acceptor aa exact_cds".split())
    assert df.read.is_unique
    df=df.merge(pd.read_table(SRC/"G3bp2_by_file.tsv")[["file","experiment","tissue"]],on="file",validate="many_to_one")
    df.to_csv(SRC/"three_choice_encode_reads.tsv.gz",sep="\t",index=False)
    summary=df.groupby(["tissue","experiment","file","exon99","exon119","acceptor","aa"]).exact_cds.agg(["size","sum"])
    summary.to_csv(SRC/"three_choice_encode_counts.tsv",sep="\t")
    print(df.groupby(["tissue","aa"]).exact_cds.agg(["size","sum"]).to_string())


if __name__=="__main__":run()
