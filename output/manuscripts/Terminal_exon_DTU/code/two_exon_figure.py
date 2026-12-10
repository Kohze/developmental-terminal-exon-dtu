"""Cortical two-exon counts and exact ENCODE start-to-stop sequence matches."""
from pathlib import Path
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.patches import Rectangle

DIR=Path(__file__).resolve().parents[1]
S=DIR/'source_data'
TITLE='Coding sequence and end position on individual G3bp2 RNAs'
CAPTION='Coding sequence and end position on individual G3bp2 RNAs. a, visual-cortex library–barcode–UMI tags resolving both exons. Amino-acid lengths under each count use the annotated start. b, hippocampal ENCODE reads with exact start-through-stop sequence matches (filled) among reads resolving both cassettes (total at right). c, aligned ends of hippocampal reads with the complete 382- or 349-amino-acid coding sequence. Symbol area represents reads with the same aligned end. Vertical rules mark the proximal, middle and distal PolyASite v3 representatives. An aligned end records the sequenced RNA boundary.'
def main():
    plt.rcParams.update({'font.size':7.5,'font.family':'DejaVu Sans','svg.fonttype':'none','pdf.fonttype':42,
                         'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.6})
    tags=pd.read_table(S/'phased_tags.tsv.gz').query('window=="route resolved"').groupby(['adjacent','cassette']).size()
    reads=pd.read_table(S/'two_exon_encode_reads.tsv.gz').query('tissue=="hippocampus" and exon99!="unresolved"').copy()
    reads['aa']=[(482 if a=='retained' else 449)-(100 if b=='skipped' else 0) for a,b in zip(reads.exon99,reads.exon119)]
    exact=reads[reads.exact_cds].copy()
    exact['window50']='other'
    for label,rep in [('proximal',92054499),('distal',92052159)]:
        exact.loc[exact.end0.sub(rep).abs()<=50,'window50']=label
    counts=[]
    all_states=pd.MultiIndex.from_product([sorted(exact.experiment.unique()),[482,449,382,349]],names=['experiment','aa'])
    for definition in ['region','window50']:
        x=exact[exact[definition].isin(['proximal','distal'])]
        tab=x.groupby(['experiment','aa',definition]).size().unstack(fill_value=0).reindex(all_states,fill_value=0)
        counts.append(tab.reset_index().assign(definition=definition))
    pd.concat(counts).to_csv(S/'two_exon_coding_by_end.tsv',sep='\t',index=False)
    fig=plt.figure(figsize=(7.2,3.8),layout='constrained')
    grid=fig.add_gridspec(2,2,width_ratios=[1,1.1],height_ratios=[1.55,1])
    a=fig.add_subplot(grid[0,0]);b=fig.add_subplot(grid[0,1]);c=fig.add_subplot(grid[1,:])
    def title(ax,label):ax.set_title(label,loc='left',fontweight='bold',fontsize=8,pad=6)
    title(a,'a   Two choices in visual cortex')
    for y,adj in enumerate(['include','skip']):
        for x,cas in enumerate(['include','skip']):
            a.add_patch(Rectangle((x-.48,y-.47),.96,.94,fc=['#deedef','#f3e4d7'][y],ec='none'))
            aa=482-33*x-100*y
            a.text(x,y-.07,f'{tags[adj,cas]:,} tags',ha='center',va='center',weight='bold')
            a.text(x,y+.22,f'{aa} aa',ha='center',va='center',fontsize=7)
    a.set(xlim=(-.5,1.5),ylim=(1.5,-.5),xticks=[0,1],xticklabels=['Retained','Skipped'],yticks=[0,1],yticklabels=['Retained','Skipped'],xlabel='99-nt exon',ylabel='119-nt exon')
    for sp in a.spines.values():sp.set_visible(False)
    a.tick_params(length=0)
    title(b,'b   Entire coding sequence in hippocampus')
    for i,aa in enumerate([482,449,382,349]):
        v=reads[reads.aa==aa];n=len(v);m=int(v.exact_cds.sum());f=100*m/n
        b.barh(i,100,height=.44,color='#e6ebeb');b.barh(i,f,height=.44,color='#216777')
        b.text(103,i,f'{m:,} / {n:,}',va='center',fontsize=7)
    b.set(xlim=(0,140),xticks=[0,50,100],yticks=range(4),yticklabels=['482 aa','449 aa','382 aa','349 aa'],xlabel='Reads with an exact coding match (%)');b.invert_yaxis()
    title(c,'c   Aligned ends of the shorter coding forms')
    q=reads[reads.exact_cds&reads.aa.isin([349,382])].groupby(['aa','end0']).size()
    for i,aa in enumerate([382,349]):
        v=q.loc[aa];c.scatter((92055053-v.index)/1000,[i]*len(v),s=10+5*v,alpha=.72,facecolor=['#216777','#a45126'][i],linewidth=.45,edgecolor='white',zorder=3)
    for rep,label in [(92054499,'Proximal'),(92053714,'Middle'),(92052159,'Distal')]:
        x=(92055053-rep)/1000;c.axvline(x,color='#91999a',ls=':',lw=.8);c.text(x,1.36,label,ha='center',fontsize=7)
    c.set(xlim=(-.12,3.15),ylim=(-.4,1.7),yticks=[0,1],yticklabels=['382 aa','349 aa'],xlabel='Distance into the terminal exon (kb, transcript orientation)')
    for ext in ['pdf','svg']:fig.savefig(DIR/f'two_exon_coding.{ext}',bbox_inches='tight',pad_inches=.05)
    plt.close(fig)
if __name__=='__main__':main()
