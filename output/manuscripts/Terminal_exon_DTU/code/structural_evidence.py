"""Draw the main evidence figure from the deposited read and configuration counts."""
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.patches import Rectangle


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "source_data"
INK, BLUE, RUST, GREY = "#172d36", "#006d77", "#9d432b", "#dce5e6"


def main():
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9,
                         "pdf.fonttype": 42, "svg.fonttype": "none",
                         "axes.spines.right": False, "axes.spines.top": False})
    fig = plt.figure(figsize=(7.1, 5.2), layout="constrained")
    rows = fig.subfigures(3, 1, height_ratios=[1.0, 1.15, 1])
    routes, odds, counts = [row.subplots() for row in rows]
    routes.set_title("a   Both cassette routes reach both aligned ends", loc="left", weight="bold", fontsize=11)
    routes.set(xlim=(0, 10), ylim=(-0.05, 2.45))
    routes.axis("off")
    for y, retained in [(1.48, True), (.65, False)]:
        routes.text(0, y, "99 nt retained" if retained else "99 nt skipped", va="center")
        for x in [2, 4.4]:
            routes.add_patch(Rectangle((x, y-.14), .48, .28, color=INK))
        if retained:
            routes.add_patch(Rectangle((3.17, y-.17), .56, .34, color=RUST))
        routes.plot([2.24, 4.65], [y, y], color=INK, lw=1, zorder=0)
        routes.plot([4.88, 5.55], [y, y], color=INK, lw=1)
        for dx, dy in [(7.15,.16), (9.2,-.16)]:
            routes.plot([5.55,5.95,dx], [y,y+dy,y+dy], color=BLUE, lw=1.5)
            routes.plot(dx, y+dy, marker="|", ms=8, color=BLUE)
    for x,label in [(7.15,"Proximal"),(9.2,"Distal")]:
        routes.text(x,2.0,label,ha="center",color=BLUE)
    support = pd.read_table(DATA / "phased_support_by_configuration.tsv").query("min_reads == 5")
    passing = support.loc[support.files_with_four > 0]
    assert passing.gene.tolist() == ["G3bp2"]
    routes.text(0, .04, f"≥5 reads per route–end combination in one file:  {len(passing)} of {len(support)} configurations  ·  "
                f"G3bp2 in {int(passing.files_with_four.iloc[0])} of 12 files", fontsize=8.5)

    odds.set_title("b   Distal versus proximal odds of 99-nt inclusion", loc="left", weight="bold", fontsize=11)
    effects = pd.read_table(DATA / "G3bp2_stratified_sensitivity.tsv").set_index("subset")
    all_files = effects.loc["all"]
    estimates = [all_files.pooled_OR, all_files.file_stratified_OR,
                 effects.loc["hippocampus","file_stratified_OR"], effects.loc["muscle","file_stratified_OR"]]
    odds.axvline(1, ls="--", lw=.9, color="#607078")
    for y,(point,subset) in enumerate(zip(estimates,[None,"all","hippocampus","muscle"])):
        if subset:
            row = effects.loc[subset]
            odds.plot([row.lower,row.upper],[y,y], color=BLUE, lw=1.6)
        odds.plot(point,y,marker="D" if y==0 else "o", ms=5,color=RUST if y==0 else BLUE)
        odds.text(1.46,y,f"{point:.2f}",va="center",ha="right", fontsize=8.5)
    odds.set(xlim=(.38,1.49),ylim=(3.55,-.55),xticks=[.5,.75,1,1.25],
             yticks=range(4), yticklabels=["All reads pooled","Within file","Hippocampus, within file","Muscle, within file"])
    odds.spines["left"].set_visible(False)
    odds.tick_params(axis="y",length=0)
    counts.axis("off")
    counts.set_title("c   Exact coding sequences and the positions of their ends",loc="left",weight="bold",fontsize=11)
    reads = pd.read_table(DATA / "two_exon_encode_counts.tsv").query(
        'tissue == "hippocampus" and exon119 == "skipped" and exon99 != "unresolved"')
    ends = pd.read_table(DATA / "two_exon_coding_by_end.tsv").groupby(["aa","definition"]).sum(numeric_only=True)
    x = [.02,.34,.61,.85]
    for xpos,label in zip(x,["Predicted form","Exact CDS /\nresolved reads","Proximal end\n±50 nt  |  atlas","Distal end\n±50 nt  |  atlas"]):
        counts.text(xpos,.73,label, transform=counts.transAxes, ha="left" if xpos==x[0] else "center",va="center", fontsize=8.7)
    counts.plot([.01,.99],[.53,.53], transform=counts.transAxes,lw=.8,color="#9ba9ad")
    for y,aa,exon in [(.37,382,"retained"),(.11,349,"skipped")]:
        subset=reads.loc[reads.exon99==exon]
        totals=[f"{aa} aa",f"{subset.loc[subset.exact_cds,'reads'].sum()} / {subset.reads.sum()}"]
        for end in ["proximal","distal"]:
            totals.append(f"{ends.loc[(aa,'window50'),end]}   |   {ends.loc[(aa,'region'),end]}")
        for xpos,label in zip(x,totals):
            counts.text(xpos,y,label,transform=counts.transAxes,ha="left" if xpos==x[0] else "center",
                        va="center",weight="bold",color=RUST if aa==349 and xpos==x[2] else INK)
    for ext in ["pdf","svg"]:
        fig.savefig(ROOT / f"structural_evidence.{ext}",bbox_inches="tight",pad_inches=.05)
    plt.close(fig)


if __name__ == "__main__":
    main()
