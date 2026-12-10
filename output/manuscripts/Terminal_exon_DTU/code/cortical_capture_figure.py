"""Render the cortical cell-class and age-component figure from the deposited counts."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[1]

def main():
    z=pd.read_table(ROOT/'source_data/cortex_class_recovery.tsv')
    pairs=pd.read_table(ROOT/'source_data/cortex_capture_decomposition.tsv')
    plt.rcParams.update({'font.size':8,'pdf.fonttype':42,'svg.fonttype':'none','axes.spines.top':False,'axes.spines.right':False})
    fig,(a,b)=plt.subplots(1,2,figsize=(7.18,3.35))
    fig.subplots_adjust(left=.112,right=.97,top=.86,bottom=.29,wspace=.50)
    y=np.arange(8)[::-1]
    r=z.pivot(index='library',columns='class',values='inclusion_pct')
    a.hlines(y,r.Glia,r.Neuron,color='#a3adb2',lw=1)
    for k,color,marker in [('Glia','#a2542e','s'),('Neuron','#21637e','o')]:
        a.scatter(r[k],y,s=19,c=color,marker=marker,label=k,zorder=3)
    a.set(yticks=y,yticklabels=[s.replace('_SC_',' ') for s in r.index],xlim=(0,100),xlabel='Proximal cassette inclusion (%)')
    a.set_title('a   Paired within each library',loc='left',fontsize=10,weight='bold')
    a.legend(frameon=False,loc='upper center',bbox_to_anchor=(.50,-.24),ncol=2,fontsize=7)
    keys=['observed_pp','barcode_mix_pp','recovery_pp','within_class_pp']
    labels=['Observed','Barcode mix','Recovery','Within class']
    for j,(k,l,col,s) in enumerate(zip(keys,labels,['#555d6b','#29816b','#ab542c','#21637e'],['D','^','s','o'])):
        b.scatter(np.arange(4)+(j-1.5)*.12,pairs[k],s=20,marker=s,c=col,label=l)
    b.axhline(0,color='.45',lw=.65)
    b.set(xticks=np.arange(4),xticklabels=[f"{l.split('_')[-1]}→{h.split('_')[-1]}" for l,h in zip(pairs.early,pairs.late)],
          ylabel='P56 minus P14 (points)',xlim=(-.40,3.4))
    b.set_title('b   Sources of the age contrast',loc='left',fontsize=10,weight='bold')
    b.legend(frameon=False,loc='upper center',bbox_to_anchor=(.50,-.22),ncol=2,fontsize=7,columnspacing=.8,handletextpad=.1)
    for ax in [a,b]:
        ax.tick_params(length=3,labelsize=7.4)
    for ext in ['pdf','svg']:
        fig.savefig(ROOT/('cortical_capture.'+ext))
    plt.close(fig)
    index=pd.read_table(ROOT/'figures.tsv')
    index=index[index.file!='cortical_capture'].reset_index(drop=True)
    index.loc[len(index)]=['cortical_capture','Cell-class recovery and cortical splice choice',
                           'Cortical G3bp2 inclusion and sampling. a, each segment connects neuronal and glial inclusion at the same proximal end in one library. b, exact decomposition of the pooled P56-minus-P14 difference, averaging all orders of replacing barcode proportions, qualifying tags per barcode and within-class inclusion. Pairs reuse the four endpoint specimens. Components are descriptive percentage-point contributions.']
    index.to_csv(ROOT/'figures.tsv',sep='\t',index=False)

if __name__=='__main__':
    main()
