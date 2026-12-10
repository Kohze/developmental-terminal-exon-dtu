"""Plot animal-level exon/end combinations and depth-qualified GTEx junction detections."""
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
import numpy as np
import pandas as pd

PAPER = Path(__file__).resolve().parents[1]
SRC = PAPER/"source_data"
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":8,"pdf.fonttype":42,"svg.fonttype":"none"})
ink,teal,pale = "#213c4a","#277779","#e5e9e9"


def main():
    animals = pd.read_table(SRC/"mouse_consensus_specimens.tsv")
    groups = ["FR","GE","IR","KA","TA","SL","SP"]
    groupsizes = [8,8,8,8,8,4,4]
    samples = [f"{g}{k}" for g,n in zip(groups,groupsizes) for k in range(1,n+1)]
    assert set(samples) == set(animals["sample"])
    endpoints = pd.read_table(SRC/"mouse_consensus_end_counts.tsv")
    outcomes = []
    for definition,sections in endpoints.groupby("definition",sort=False):
        wide = sections.assign(both=sections.retained99.gt(0) & sections.bypassed99.gt(0)).pivot(index="sample",columns="end",values="both")
        outcomes.append((wide.proximal & wide.distal).reindex(samples).values)
    counts = pd.read_table(SRC/"independent_mouse_counts.tsv")
    bypass = counts.loc[counts.method.eq("consensus") & counts.rule.eq("exact8")].set_index("sample").bypassed
    outcomes.append(bypass.reindex(samples).gt(0).values)
    fig = plt.figure(figsize=(7.2,6.65))
    ax = fig.add_axes([.245,.72,.68,.155])
    fig.text(.017,.975,"a",fontsize=13,weight="bold",color=ink)
    fig.text(.065,.978,"Splice and end configurations in 48 individual mouse brains",fontsize=10,weight="bold",color=ink,va="center")
    fig.text(.065,.936,"Each column represents one male. A filled cell marks recovery of the indicated configuration.",fontsize=8,color=ink)
    ax.imshow(np.array(outcomes),cmap=ListedColormap([pale,teal]),aspect="auto",interpolation="nearest",vmin=0,vmax=1)
    labels = ["99 nt, M21 windows","99 nt, PolyASite v2","99 nt, PolyASite v3","119 nt, bypass"]
    ax.set_yticks(range(4),labels)
    ax.set_xticks([])
    ax.tick_params(length=0)
    for k in np.arange(.5,48,1):
        ax.axvline(k,color="white",lw=.4)
    for k in [.5,1.5,2.5]:
        ax.axhline(k,color="white",lw=1)
    for off,n,group in zip(np.cumsum([0]+groupsizes[:-1]),groupsizes,groups):
        if off:
            ax.axvline(off-.5,color="white",lw=2.2)
        ax.text(off+(n-1)/2,-.69,group,ha="center",va="bottom",fontsize=8)
    for i,yes in enumerate(outcomes):
        ax.text(48.2,i,str(sum(yes)),va="center",color=ink,fontsize=8,weight="bold")
    for spine in ax.spines.values():
        spine.set_visible(False)
    fig.text(.065,.665,"The first three rows require both 99-nt routes at both the proximal and distal ends in one animal.",color=ink,fontsize=8)
    fig.text(.017,.59,"b",fontsize=13,weight="bold",color=ink)
    fig.text(.065,.594,"Direct 119-nt bypass junction in human brain and spinal cord",fontsize=10,weight="bold",color=ink,va="center")
    fig.text(.065,.55,"Donors with ≥2 uniquely mapped bypass reads among donors with local depth ≥20 in each region",fontsize=8,color=ink)
    h = pd.read_table(SRC/"gtex_donor_region_summary.tsv")
    h = h[h.min_local_depth.eq(20) & h.region.ne("Any eligible region")].copy()
    h["region"] = (h.region.str.removeprefix("Brain - ").str.replace(" (basal ganglia)","",regex=False)
                   .str.replace("Spinal cord (cervical c-1)","Cervical spinal cord",regex=False)
                   .str.replace("Anterior cingulate cortex (BA24)","Anterior cingulate (BA24)",regex=False))
    h["pct"] = h.bypass_ge2/h.donors_eligible*100
    h = h.sort_values("pct")
    ax = fig.add_axes([.315,.096,.61,.41])
    y = np.arange(len(h))
    ax.hlines(y,0,h.pct,color="#b8cbd0",lw=2,zorder=2)
    ax.scatter(h.pct,y,s=17,color=teal,zorder=3)
    for i,r in enumerate(h.itertuples()):
        ax.text(r.pct+1,i,f"{r.bypass_ge2}/{r.donors_eligible}",va="center",fontsize=7.3,color=ink)
    ax.set_yticks(y,h.region)
    ax.set_xlim(0,53)
    ax.set_xticks([0,10,20,30,40,50])
    ax.set_xlabel("Donors meeting the bypass criterion (%)",labelpad=4)
    ax.grid(axis="x",color="#e5e9e9",lw=.7)
    ax.tick_params(axis="y",length=0)
    for side in ["top","right","left"]:
        ax.spines[side].set_visible(False)
    for ext in ("pdf","svg"):
        fig.savefig(PAPER/f"individual_recurrence.{ext}")
    plt.close(fig)


if __name__ == "__main__":
    main()
