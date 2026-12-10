"""Plot continuous aligned ends and the effect of using narrower atlas intervals."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
S = ROOT / "source_data"


def main():
    reads = pd.read_table(S / "g3bp2_alignment_ends.tsv.gz")
    atlas = pd.read_table(S / "g3bp2_polyasite_clusters.tsv")
    audit = pd.read_table(S / "terminal_region_audit.tsv").set_index("version")
    positions = [92054498,92053715,92052160]
    regions = ["Proximal","Middle","Distal"]
    boundary = 92055053
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":9,"pdf.fonttype":42,
                         "svg.fonttype":"none","axes.spines.right":False,"axes.spines.top":False})
    fig = plt.figure(figsize=(7.1,5.25),layout="constrained")
    top, center, bottom = fig.subfigures(3, 1, height_ratios=[1.55,1,1.12])
    profile, counts, odds = top.subplots(), center.subplots(), bottom.subplots()
    profile.set_title("a   Aligned ends across the screened terminal region",loc="left",weight="bold",fontsize=10)
    offsets = boundary - reads.end_3prime
    bins = np.arange(0,3310,10)
    assert offsets.between(bins[0],bins[-1]).all()
    for route,label,col,style in [("include","99 nt retained","#006d77","-"),("skip","99 nt skipped","#9d432b","--")]:
        h,_ = np.histogram(offsets[reads.route==route], bins=bins)
        profile.stairs(h,bins/1000,lw=1.1,color=col,ls=style,label=label)
    for region,pos in zip(regions,positions):
        x = (boundary-pos)/1000
        profile.axvline(x,color="#728084",ls=":",lw=.8,zorder=0)
        profile.text(x,5400,region,ha="center",fontsize=8)
    profile.set(xlim=(0,3.3),yscale="symlog",ylim=(0,13500),yticks=[0,10,100,1000],
                yticklabels=["0","10","100","1,000"],ylabel="Reads / 10 nt",
                xlabel="Distance from the terminal splice boundary (kb)")
    profile.legend(frameon=False,loc="upper center",bbox_to_anchor=(.69,.99),fontsize=8)
    counts.axis("off")
    counts.set_title("b   Both routes in at least 11 files under the bulk interval definition",loc="left",weight="bold",fontsize=10)
    columns=[.02,.37,.63,.88]
    for x,label in zip(columns,["Region","Bulk atlas\nretained / skipped","Single-cell atlas\nretained / skipped","Both routes in bulk interval\nENCODE files / 12"]):
        counts.text(x,.77,label,ha="left" if x==columns[0] else "center",va="center",fontsize=8,transform=counts.transAxes)
    counts.plot([.01,.99],[.58,.58],color="#a4afb2",lw=.8,transform=counts.transAxes)
    for y,region,pos in zip([.44,.26,.08],regions,positions):
        selected=atlas[atlas.rep_base0.sub(pos).abs()<=3].set_index("version")
        bulk,sc=selected.loc[2.0],selected.loc[3.0]
        labels=[region,f"{bulk.include:,} / {bulk.skip:,}",f"{sc.include:,} / {sc.skip:,}",f"{bulk.both_files} / 12"]
        for x,label in zip(columns,labels):
            counts.text(x,y,label,ha="left" if x==columns[0] else "center",va="center",
                        fontsize=9,transform=counts.transAxes)
    odds.set_title("c   Middle versus proximal odds of retaining the 99-nt cassette",
                   loc="left",weight="bold",fontsize=10)
    odds.axvline(1,ls=":",color="#728084",lw=1,zorder=0)
    for version,y in [(2.0,1),(3.0,0)]:
        row = audit.loc[version]
        odds.plot(row.pooled_inclusion_OR,y,"D",color="#9d432b",ms=5,
                  label="Pooled reads" if version==2 else None)
        estimate = row.file_MH_inclusion_OR
        errors = [[estimate-row.file_MH_95_lower],[row.file_MH_95_upper-estimate]]
        odds.errorbar(estimate,y,xerr=errors,fmt="o",capsize=3,color="#006d77",ms=5,
                      label="Within files (95% interval)" if version==2 else None)
    odds.set(xscale="log",xlim=(.22,2),ylim=(-.5,2.1),yticks=[1,0],
             yticklabels=["Bulk v2","Single-cell v3"],xlabel="Inclusion odds ratio")
    odds.set_xticks([.25,.5,1,2],labels=["0.25","0.5","1","2"])
    odds.minorticks_off()
    odds.legend(loc="upper left",ncol=2,frameon=False,fontsize=8)
    for ext in ["pdf","svg"]:
        fig.savefig(ROOT / f"end_landscape.{ext}",bbox_inches="tight",pad_inches=.05)
    plt.close(fig)


if __name__ == "__main__":
    main()
