"""Transfer the original 17 route–end configurations to the E14.5 cortical archive."""
from argparse import ArgumentParser
from collections import defaultdict
import gzip
import re
from pathlib import Path
import pandas as pd
from two_exon_reads import ROOT, SRC

def main(path):
    panel=pd.read_table(SRC/"configurations.tsv")
    tx=set(panel.transcript_A);exons=defaultdict(list)
    with gzip.open(ROOT/"analysis/tissue_switches/heart_reference/gencode.vM21.primary_assembly.annotation.gtf.gz","rt") as f:
        for line in f:
            if "\texon\t" not in line:continue
            k=re.search(r'transcript_id "([^"]+)',line)[1]
            if k in tx:
                v=line.split("\t");exons[k].append((v[0],v[6],int(v[3])-1,int(v[4])))
    targets=defaultdict(list)
    for r in panel.itertuples():
        es=sorted(exons[r.transcript_A]);plus=es[0][1]=="+"
        bound=es[-1][2] if plus else es[0][3]
        a,b,c,d=map(int,r.event.split(":")[1].split("-"))
        targets[es[0][0]].append((r.id,r.gene,plus,bound,r.proximal,r.distal,a,b,c,d))
    out=[]
    with path.open() as f:
        for line in f:
            v=line.rstrip().split("\t")
            lo,hi=int(v[7]),int(v[8])
            if int(v[11])<30:continue
            hits=[t for t in targets[v[5]] if lo<t[7] and hi>t[8] and lo<=t[3]<=hi]
            if not hits:continue
            tags={z.split(":",2)[0]:z.split(":",2)[2] for z in v[12:]}
            if tags.get("tp")!="P":continue
            cigar=[(int(n),op) for n,op in re.findall(r"(\d+)([MIDNSHP=X])",tags["cg"])]
            cursor=lo;good=set();junctions=[]
            for i,(n,op) in enumerate(cigar):
                if op=="N":
                    edge=(cursor,cursor+n);junctions.append(edge)
                    if 0<i<len(cigar)-1 and all(cigar[j][1] in ["M","=","X"] and cigar[j][0]>=8 for j in [i-1,i+1]):good.add(edge)
                if op in "MDN=X":cursor+=n
            assert cursor==hi
            for k,g,plus,bound,prox,dist,a,b,c,d in hits:
                if not junctions or (junctions[-1][1] if plus else junctions[0][0])!=bound:continue
                inc={(a,b),(c,d)};skip=(a,d)
                if inc<=good and skip not in good:route="include"
                elif skip in good and inc.isdisjoint(good):route="skip"
                else:continue
                tip=hi if plus else lo
                end="proximal" if abs(tip-prox)<=50 else "distal" if abs(tip-dist)<=50 else "outside"
                out.append([k,g,v[0].split(".")[0],v[0],route,tip,end])
    d=pd.DataFrame(out,columns="id gene run record route end0 window".split())
    assert not d.duplicated(["id","record"]).any()
    d.to_csv(SRC/"fetal_configuration_records.tsv.gz",sep="\t",index=False)
    combos=pd.MultiIndex.from_product([panel.id,["include","skip"],["proximal","distal"]],names=["id","route","window"])
    counts=d[d.window!="outside"].groupby(["id","route","window"]).size().reindex(combos,fill_value=0).rename("records").reset_index().merge(panel[["id","gene"]],on="id")
    counts.to_csv(SRC/"fetal_configuration_counts.tsv",sep="\t",index=False)
    print(counts.groupby("gene").records.agg(["min","sum"]).to_string())

if __name__=="__main__":
    cli=ArgumentParser();cli.add_argument("paf",type=Path);main(cli.parse_args().paf)
