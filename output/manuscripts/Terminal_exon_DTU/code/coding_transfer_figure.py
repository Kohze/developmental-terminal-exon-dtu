"""Plot the predicted domain change, exact mouse coding matches and human RNA support."""
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np
import pandas as pd

P=Path(__file__).resolve().parents[1]
S=P/"source_data"

if __name__=="__main__":
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":8,"pdf.fonttype":42,"svg.fonttype":"none",
                         "axes.spines.top":False,"axes.spines.right":False})
    fig=plt.figure(figsize=(7.1,5.1),layout="constrained")
    grid=fig.add_gridspec(2,2,width_ratios=[1.15,1],height_ratios=[.85,1.3])
    a=fig.add_subplot(grid[0,:]);b=fig.add_subplot(grid[1,0]);c=fig.add_subplot(grid[1,1])
    ink,blue,rust="#243b49","#146f7b","#ae4f30"
    a.set_title("a   The 119-nt bypass interrupts the RNA-recognition motif",loc="left",weight="bold")
    domains=pd.read_table(S/"g3bp2_domains.tsv").set_index("feature")
    for y,end in [(1,482),(0,382)]:
        canonical=end if y==1 else 352
        a.plot([1,canonical],[y,y],color=ink,lw=2.2)
        for label,color in [("NTF2","#5093a3"),("RRM","#815c99"),("RG-rich region","#d0aa65")]:
            v=domains.loc[label];right=min(canonical,v.end)
            if right<v.start:continue
            a.add_patch(Rectangle((v.start,y-.13),right-v.start+1,.26,color=color))
            if y: a.text((v.start+right)/2,y+.2,label,ha="center",fontsize=7.5)
        if y==0:
            a.add_patch(Rectangle((353,-.13),30,.26,color=rust))
            a.text(389,0,"30-aa alternative tail",va="center",fontsize=7,color=rust)
    a.set(xlim=(0,500),ylim=(-.37,1.53),xlabel="Amino-acid position (99-nt exon retained)")
    a.set_yticks([0,1],["119 nt skipped","119 nt retained"]);a.spines["left"].set_visible(False);a.tick_params(axis="y",length=0)
    fetal=pd.read_table(S/"fetal_acceptor_validation.tsv").query("confirmed_junctions and exact_cds")
    enc=pd.read_table(S/"three_choice_encode_reads.tsv.gz").query("exact_cds")
    rows=[482,480,449,447,382,380,349,347]
    tab=pd.concat([fetal.aa.value_counts(),enc.loc[enc.tissue=="hippocampus","aa"].value_counts(),
                   enc.loc[enc.tissue=="muscle","aa"].value_counts()],axis=1).reindex(rows).fillna(0).to_numpy(int)
    b.imshow(np.log10(1+tab),cmap="Blues",aspect="auto",vmin=0,vmax=3.7)
    for i,j in np.ndindex(tab.shape):
        b.text(j,i,f"{tab[i,j]:,}",ha="center",va="center",color="white" if tab[i,j]>=190 else ink)
    b.set_xticks(range(3),["E14.5 cortex","Hippocampus","Muscle"],fontsize=7)
    b.set_yticks(range(8),[str(n) for n in rows]);b.set_ylabel("Predicted length (aa)")
    b.set_title("b   Exact mouse coding matches",loc="left",weight="bold")
    for k in b.spines:b.spines[k].set_visible(False)
    human=pd.read_table(S/"human_cortex_transcript_counts.tsv.gz").query("exon99=='retained' and exon119=='skipped'")
    support=human.groupby(["metric","group","sample"])["count"].sum()
    values=support.loc["fullLength"]
    hist=values.value_counts().reindex(range(6),fill_value=0)
    bars=c.bar(hist.index,hist.values,width=.72,color=["#aab7bf"]+[blue]*5)
    c.bar_label(bars,fontsize=8,padding=2)
    c.set_title("c   Human 381-aa models",loc="left",weight="bold")
    c.set_xlabel("Full-length assignments per library");c.set_ylabel("Frontal-cortex libraries")
    c.set_ylim(0,110);c.set_xticks(range(6))
    for ext in ["pdf","svg"]:fig.savefig(P/("coding_transfer."+ext),bbox_inches="tight",pad_inches=.05)
