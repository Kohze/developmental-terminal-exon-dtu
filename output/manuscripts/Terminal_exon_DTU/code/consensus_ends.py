"""Classify consensus endpoints in uniquely lifted intervals from the molecular screen."""
from pathlib import Path
import gzip

import pandas as pd

SRC = Path(__file__).resolve().parents[1] / "source_data"


def chain_blocks():
    blocks = []
    with gzip.open(SRC/"mm10ToMm39.over.chain.gz","rt") as lines:
        for line in lines:
            if line.startswith("chain "):
                h = line.split()
                use = h[2] == h[7] == "chr5" and h[4] == h[9] == "+"
                source,target = int(h[5]),int(h[10])
            elif line.strip():
                size,*indel = map(int,line.split())
                if use:
                    blocks.append((source,source+size,target))
                if indel:
                    source += size+indel[0]
                    target += size+indel[1]
    return blocks


def main():
    blocks = chain_blocks()
    def lift(start,stop):
        offset, = [target-old for old,end,target in blocks if old <= start < stop <= end]
        return start+offset,stop+offset
    assert lift(92055052,92055053)[1] == 92202912
    regions = [["M21 +/-50","proximal",92054499-50,92054499+51],["M21 +/-50","distal",92052163-50,92052163+51]]
    atlas = pd.read_table(SRC/"g3bp2_polyasite_clusters.tsv",dtype={"version":str})
    for version,middle,distal in (("2.0",92053716,92052161),("3.0",92053714,92052159)):
        for end,base in (("proximal",92054499),("middle",middle),("distal",distal)):
            r, = atlas.loc[atlas.version.eq(version) & atlas.rep_base0.eq(base-1)].itertuples()
            regions.append(["PolyASite v"+version,end,r.start,r.stop])
    defs = pd.DataFrame([row+list(lift(*row[2:])) for row in regions],
                        columns=["definition","end","mm10_start0","mm10_stop0","mm39_start0","mm39_stop0"])
    defs.to_csv(SRC/"mouse_consensus_end_intervals.tsv",sep="\t",index=False)
    raw = pd.read_table(SRC/"independent_mouse_records.tsv.gz")
    wild = raw.loc[raw.method.eq("consensus") & raw.first_intron_left0.eq(92202912)]
    meta = pd.read_table(SRC/"mouse_consensus_specimens.tsv")
    out = []
    for r in defs.itertuples():
        s = wild.loc[wild.aligned_left0.between(r.mm39_start0,r.mm39_stop0-1)]
        for sample in meta["sample"]:
            sub = s.loc[s["sample"].eq(sample)]
            out.append([r.definition,r.end,sample,
                        *(int(sub.exon99.eq(x).sum()) for x in ("retained","bypassed")),
                        *(int(sub.exon119_anchor8.eq(x).sum()) for x in ("retained","bypassed"))])
    df = pd.DataFrame(out,columns=["definition","end","sample","retained99","bypassed99","retained119","bypassed119"])
    df.to_csv(SRC/"mouse_consensus_end_counts.tsv",sep="\t",index=False)
    df["both99"] = df.retained99.gt(0) & df.bypassed99.gt(0)
    print(df.groupby(["definition","end"])[["retained99","bypassed99","both99","bypassed119"]].sum())
    for name,q in df.groupby("definition"):
        wide = q.pivot(index="sample",columns="end",values="both99")
        print(name,"both 99 routes at proximal and distal within individual",int((wide.proximal & wide.distal).sum()))
        e = q.pivot(index="sample",columns="end",values="bypassed119").gt(0)
        print("119-bypass positives by end",e.sum().to_dict(),"proximal and distal together",int((e.proximal & e.distal).sum()))


if __name__ == "__main__":
    main()
