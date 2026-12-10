"""Verify fetal-record CDS identity and whole-genome alignments for all phased tags."""
import argparse
import gzip
import re
from pathlib import Path
import pandas as pd
from fetal_cds_transfer import reverse
from third_splice_choice import ACCEPTORS, models
from two_exon_reads import EDGES, SRC


def main(folder,paf):
    df=pd.read_table(SRC/"fetal_cds_records.tsv")
    phased=df.loc[df.phased].set_index("record")
    words,_=models()
    align={}
    with paf.open() as f:
        for line in f:
            i=line.index("\t")
            if line[:i] not in phased.index:continue
            a=line.rstrip().split("\t");tags={t.split(":",2)[0]:t.split(":",2)[2] for t in a[12:]}
            if tags.get("tp")!="P":continue
            cigar=[(int(n),op) for n,op in re.findall(r"(\d+)([MIDNSHP=X])",tags["cg"])]
            pos=int(a[7]);gaps=set()
            for i,(n,op) in enumerate(cigar):
                if op=="N" and 0<i<len(cigar)-1 and all(cigar[j][1] in ["M","=","X"] and cigar[j][0]>=8 for j in [i-1,i+1]):
                    gaps.add((pos,pos+n))
                if op in "MDN=X":pos+=n
            assert pos==int(a[8]) and a[0] not in align
            align[a[0]]=(a[5],int(a[7]),pos,int(a[11]),int(tags["NM"]),gaps)
    rows=[]
    for r in pd.read_table(SRC/"fetal_cds_inputs.tsv").itertuples():
        with gzip.open(folder/(r.run+"_subreads.fastq.gz"),"rb") as f:
            while h:=f.readline():
                seq=f.readline().strip();f.readline();f.readline();rid=h.split()[0][1:].decode()
                if rid not in phased.index:continue
                v=phased.loc[rid]; chrom,lo,hi,mapq,nm,gaps=align[rid]
                expected=set(EDGES[:2] if v.exon99=="retained" else EDGES[2:3])|set(EDGES[3:5] if v.exon119=="retained" else EDGES[5:])
                genomic_ok=chrom=="chr5" and mapq>=30 and expected<=gaps
                hits=[label for label,edge in zip(["reference","alternative"],ACCEPTORS) if edge in gaps]
                site=hits[0] if len(hits)==1 else "unresolved"
                if site=="unresolved":exact=False;aa=0
                else:
                    word=words[v.exon99,v.exon119,site];aa=len(word)//3-1;exact=(word in seq or reverse(word) in seq)
                rows.append([rid,r.population,v.exon99,v.exon119,chrom,lo,hi,mapq,nm,genomic_ok,site,aa,exact])
    out=pd.DataFrame(rows,columns="record population exon99 exon119 chrom start end mapq edit_distance confirmed_junctions acceptor aa exact_cds".split())
    assert len(out)==len(phased)
    out.to_csv(SRC/"fetal_acceptor_validation.tsv",sep="\t",index=False)
    print(out[out.confirmed_junctions].groupby(["exon119","aa"]).exact_cds.agg(["sum","size"]).to_string())


if __name__=="__main__":
    cli=argparse.ArgumentParser();cli.add_argument("folder",type=Path);cli.add_argument("paf",type=Path)
    args=cli.parse_args();main(args.folder,args.paf)
