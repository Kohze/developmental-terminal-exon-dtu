"""Recount all three G3bp2 choices on single postnatal barcode–UMI records."""
from argparse import ArgumentParser
from collections import defaultdict
from pathlib import Path
import pandas as pd
from third_splice_choice import ACCEPTORS
from two_exon_reads import EDGES, SRC
from verify_cortical_phase import records


def main(folder,extracts):
    def key(edge):return f"chr5_{edge[0]+1}_{edge[1]}_-".encode()
    def route(chain,edges):
        a,b,c=map(key,edges)
        if a in chain and b in chain and c not in chain:return "retained"
        if c in chain and a not in chain and b not in chain:return "skipped"
    out=[]
    for lib in pd.read_table(SRC/"cortex_archives.tsv").itertuples():
        tags=defaultdict(set);n=0
        with records(folder,lib,extracts) as f:
            for line in f:
                v=line.rstrip().split(b"\t")
                if not v[1].startswith(b"ENSMUSG00000029405"):continue
                n+=1;chain=set(v[5].split(b";%;"))
                a,b=route(chain,EDGES[:3]),route(chain,EDGES[3:])
                hits=[lab for e,lab in zip(ACCEPTORS,["reference","alternative"]) if key(e) in chain]
                # Require the complete configuration on one record before deduplicating.
                if a and b and len(hits)==1:tags[v[3],v[4]].add((a,b,hits[0],v[2].decode()))
        assert n==lib.assigned_g3bp2
        for (barcode,umi),calls in tags.items():
            if len(calls)!=1:continue
            a,b,site,cell=next(iter(calls))
            out.append([lib.library,barcode.decode(),umi.decode(),cell,a,b,site])
    d=pd.DataFrame(out,columns="library barcode umi cell_class exon99 exon119 acceptor".split())
    d.to_csv(SRC/"cortical_three_choice_tags.tsv.gz",sep="\t",index=False)
    stats=d.groupby(["library","exon99","exon119","acceptor"]).size().rename("tags")
    stats.to_csv(SRC/"cortical_three_choice_counts.tsv",sep="\t")
    print(d.groupby(["exon99","exon119","acceptor"]).library.agg(["size","nunique"]).to_string())


if __name__=="__main__":
    cli=ArgumentParser();cli.add_argument("folder",type=Path);cli.add_argument("--extracts",action="store_true")
    args=cli.parse_args();main(args.folder,args.extracts)
