"""Build candidate-level supplementary figures from the deposited study tables."""
from pathlib import Path
import sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.colors import LinearSegmentedColormap
import numpy as np
import pandas as pd

ROOT = Path('output/manuscripts')
NAVY, TEAL, ORANGE = '#153d54', '#148078', '#bb582c'
LIGHT = '#d5dfe1'
CM = LinearSegmentedColormap.from_list('evidence', ['#f5f8f6', '#aed6c7', '#469887', '#105263'])
plt.rcParams.update({'font.size': 9, 'axes.titlesize': 10, 'axes.labelsize': 9,
                     'axes.spines.top': False, 'axes.spines.right': False,
                     'font.family': 'DejaVu Sans', 'pdf.fonttype': 42})

def sheet(series, page, title, caption, foot):
    fig = plt.figure(figsize=(11.6, 8.3))
    fig.text(.055, .958, series.upper() + '   /   SUPPLEMENTARY FIGURE S' + str(page),
             color=TEAL, weight='bold', size=10)
    fig.text(.055, .90, title, color=NAVY, weight='bold', size=20)
    fig.text(.055, .855, caption, size=9)
    fig.text(.055, .04, foot, color=NAVY, size=8)
    return fig

def save(pdf, fig):
    from print_artwork import prepare
    prepare(fig,supplementary=True)
    pdf.savefig(fig)
    plt.close(fig)

def counts(ax, values, names, cols, title):
    a = values.to_numpy(dtype=int)
    ax.imshow(np.log1p(a), aspect='auto', cmap=CM, vmin=0, vmax=max(1, np.log1p(a).max()))
    for (i,j), v in np.ndenumerate(a):
        col = 'white' if np.log1p(v) > max(1, np.log1p(a).max()) * .70 else NAVY
        ax.text(j, i, str(v), ha='center', va='center', color=col, size=8)
    ax.set_xticks(range(len(cols)), cols, fontsize=8)
    ax.set_yticks(range(len(names)), names, fontsize=8)
    ax.set_title(title, loc='left', weight='bold')
    ax.tick_params(length=0)

def terminal(src, pdf):
    cfg = src('configurations.tsv')
    diff = src('adjacent_stage_changes.tsv')
    records = src('encode_phased_reads.tsv').query("filter == 'all'")
    files = sorted(src('encode_bam_manifest.tsv').file)
    cortex = src('visual_cortex_molecules.tsv')
    cortex = cortex[(cortex.radius==50) & cortex.PAS_required.eq(1)].copy()
    cortex['library'] = cortex.age + ' / ' + cortex.specimen
    libs = sorted(cortex.library.unique())
    cols = pd.MultiIndex.from_product([['short','long'], ['include','skip']])
    for page,r in enumerate(cfg.itertuples(), 1):
        fig = sheet('Terminal-exon DTU',page,r.gene+'   |   Terminal configurations',
                    r.event+'    •    Proximal end '+f'{r.proximal:,}'+'    •    Distal end '+f'{r.distal:,}',
                    'Bulk points are adjacent stages within a tissue. Counts show reads or molecules satisfying the specified junction and end criteria. Zero denotes no qualifying observation.')
        grid = fig.add_gridspec(2,2,left=.105,right=.965,top=.785,bottom=.115,wspace=.36,hspace=.50,height_ratios=[.8,1.3])
        z=diff[diff.k.eq(r.id)]
        for col, measures in enumerate([['end'],['left','right']]):
            ax=fig.add_subplot(grid[0,col])
            ax.set_title(['A    Terminal coverage and transcript share','B    Internal junctions and transcript share'][col],loc='left',weight='bold')
            if z.empty:
                ax.text(.5,.52,'No eligible bulk contrasts',transform=ax.transAxes,ha='center',color=NAVY)
                ax.set(xticks=[],yticks=[])
                continue
            for key, color in zip(measures,[TEAL,ORANGE]):
                ax.scatter(z[key],z.share,c=color,s=17,alpha=.72,label=key)
            ax.axhline(0,color=LIGHT,zorder=0)
            ax.axvline(0,color=LIGHT,zorder=0)
            ax.set_xlabel(['Change in extended / common coverage ratio','Change in oriented junction usage (pp)'][col])
            ax.set_ylabel('Distal-model share change (pp)')
            if col:ax.legend(frameon=False,fontsize=8,ncol=2)
        for i,(frame,index,rows,val) in enumerate([(records,'file',files,'reads'),(cortex,'library',libs,'molecules')]):
            sub=frame[frame.configuration.eq(r.id)]
            matrix=sub.pivot_table(index=index,columns=['terminal','route'],values=val,aggfunc='sum')
            matrix=matrix.reindex(index=rows,columns=cols).fillna(0)
            counts(fig.add_subplot(grid[1,i]),matrix,rows,['Prox. incl.','Prox. skip','Dist. incl.','Dist. skip'],
                   ['C    Independent ENCODE alignments','D    Visual cortex with annotated poly(A) site'][i])
        save(pdf,fig)

def cardiac(src,pdf):
    d=src('discovery_candidates_by_library.tsv')
    for page,((gene,event),group) in enumerate(d.groupby(['gene','event']),1):
        fig=sheet('Cardiac TET splicing',page,gene+'   |   Perturbation by specimen',event,
                  'Each column contains two control and two perturbation libraries. Coverage includes all partners of that outer anchor. SETD2 accession metadata are discussed in the article.')
        grid=fig.add_gridspec(2,3,left=.08,right=.98,top=.77,bottom=.18,hspace=.43,wspace=.30)
        for i,(study,label) in enumerate([('culture','Cultured cardiomyocytes'),('Tet2/3','Fetal Tet2/3'),('Setd2','Fetal Setd2')]):
            z=group[group.study.eq(study)].sort_values(['condition','run'])
            x=np.arange(len(z))
            for j in range(2):
                ax=fig.add_subplot(grid[j,i])
                for a,(num,den,color) in enumerate([('L','DL',TEAL),('R','DR',ORANGE)]):
                    v=100*z[num]/z[den].replace(0,np.nan) if j==0 else z[den]
                    ax.scatter(x+(a-.5)*.16,v,color=color,s=33,label=['Left','Right'][a])
                ax.axvline(1.5,color=LIGHT)
                ax.set_xlim(-.45,3.45)
                if j==0:
                    ax.set_title(label,loc='left',weight='bold')
                    ax.set_xticks([.5,2.5],['Control','Perturbation'])
                    ax.set_ylim(-3,103)
                    if i==0:ax.legend(frameon=False,ncol=2,fontsize=8)
                else:
                    ax.set_xticks(x,z.run,rotation=35,ha='right',fontsize=8)
                    ax.set_yscale('symlog',linthresh=10)
                    ax.axhline(20,color='#81949a',lw=.8,ls='--')
                    ax.set_ylim(bottom=-1,top=max(25,z[['DL','DR']].max().max()*1.25))
                if i==0:ax.set_ylabel('Inclusion (%)' if j==0 else 'Anchor depth (reads)')
        save(pdf,fig)

def liver(src,pdf):
    d=src('postnatal_trajectory_specimens.tsv.gz')
    ind=src('independent_birth_leads_encode_specimens.tsv.gz')
    stages=src('paired_junction_and_transcript_usage.tsv')[['biosample','stage']].drop_duplicates()
    ind=ind.merge(stages,validate='many_to_one')
    ages=sorted(d.day.unique())
    for page,((gene,event),group) in enumerate(d.groupby(['gene','event']),1):
        fig=sheet('Perinatal liver',page,gene+'   |   Developmental trajectory',event,
                  'Upper panels use all partners at each outer anchor. ENCODE panels use inclusion plus direct bypass. Hollow symbols mark anchor depths below 20. Lines connect specimen means.')
        grid=fig.add_gridspec(2,2,left=.08,right=.97,top=.77,bottom=.15,hspace=.52,wspace=.25)
        for i,side in enumerate(['left','right']):
            color=[TEAL,ORANGE][i]
            ax=fig.add_subplot(grid[0,i])
            av=group.groupby('day')[side].mean().reindex(ages)
            ax.plot(range(len(ages)),av,color=color,lw=1.6)
            for r in group.itertuples():
                x=ages.index(r.day)+(r.rep-2)*.10
                ax.scatter(x,getattr(r,side),s=16,facecolor=color if getattr(r,side+'_total')>=20 else 'white',edgecolor=color)
            ax.set_xticks(range(len(ages)),ages,fontsize=8)
            ax.set_xlabel('Day relative to birth (categorical spacing)')
            ax.set_title('AB'[i]+'    Whole liver, '+side+' anchor',loc='left',weight='bold')
            ax.set_ylim(-4,104);ax.set_ylabel('Inclusion (%)')
            ax=fig.add_subplot(grid[1,i])
            e=ind[ind.event.eq(event)].sort_values(['stage','biosample'])
            n=e[side+'_inclusion'];den=n+e.skipping
            for x,(s,part) in enumerate(e.groupby('stage',sort=True)):
                vals=100*n.loc[part.index]/den.loc[part.index].replace(0,np.nan)
                ax.hlines(vals.mean(),x-.21,x+.21,color=color)
                for off,(idx,v) in zip([-.07,.07],vals.items()):
                    ax.scatter(x+off,v,s=36,edgecolor=color,facecolor=color if den.loc[idx]>=20 else 'white')
                    ax.text(x+off, max(0,v)-6 if pd.notna(v) and v>18 else (v+6 if pd.notna(v) else 5),str(den.loc[idx]),
                            ha='right' if off<0 else 'left',fontsize=7,color=NAVY)
            ax.set(xlim=(-.48,2.48),ylim=(-4,104),ylabel='Inclusion (%)')
            ax.set_xticks([0,1,2],['E16.5','E18','P0'])
            ax.set_title('CD'[i]+'    Independent ENCODE liver, '+side+' anchor',loc='left',weight='bold')
            ax.set_xlabel('Two specimens per stage; labels give informative read depth')
        save(pdf,fig)

def brain(src,pdf):
    d=src('atlas_sequences_and_flanks.tsv.gz').query('case and zero').copy()
    d=d.merge(src('mouse_coding_context.tsv.gz')[['mouse_id','genes']],on='mouse_id',validate='one_to_one')
    pt=src('ptbp_events_crosswalk.tsv').groupby('mouse_id')['DeltaPSI.Ptbp1_2_vs_Ctrl'].median()*100
    windows=[0,10,25,50,100,250]
    d['width']=[max(w for w in windows if row['mouse_cpg_pm'+str(w)]==0 and row['human_cpg_pm'+str(w)]==0) for _,row in d.iterrows()]
    d=d.sort_values(['width','genes','mouse_id'],ascending=[False,True,True])
    for off in range(0,len(d),12):
        z=d.iloc[off:off+12]
        fig=sheet('Conserved brain cassettes',off//12+1,'CpG counts around orthologous cassette exons',
                  'Concordant developmental changes; zero CpGs inside both exons. Rows '+str(off+1)+'–'+str(off+len(z))+' of '+str(len(d))+', ordered by the widest shared CpG-free window.',
                  'Columns give added bases on each flank. PTBP is median double-knockdown ΔPSI in percentage points across matched published contexts; a dash marks no matched estimate.')
        grid=fig.add_gridspec(1,3,left=.25,right=.98,top=.775,bottom=.17,wspace=.17,width_ratios=[1,1,.8])
        for i,sp in enumerate(['mouse','human']):
            ax=fig.add_subplot(grid[0,i])
            a=z[[sp+'_cpg_pm'+str(w) for w in windows]].to_numpy(dtype=int)
            ax.imshow(np.log1p(a),cmap=CM,aspect='auto',vmin=0,vmax=np.log1p(30))
            for (row,col),v in np.ndenumerate(a):
                ax.text(col,row,str(v),ha='center',va='center',color='white' if v>9 else NAVY,fontsize=9)
            ax.set_yticks(np.arange(len(z)))
            ax.set_yticklabels([str(g if pd.notna(g) else '—')+'   '+str(m)+' / '+str(h) for g,m,h in zip(z.genes,z.mouse_id,z.human_id)] if i==0 else [],fontsize=7)
            ax.set_xticks(range(6),windows)
            ax.set_xlabel('Symmetric flank (nt)');ax.set_title(sp.title()+' CpG count',weight='bold')
            ax.tick_params(length=0)
        ax=fig.add_subplot(grid[0,2])
        ax.set(xlim=(-.5,2.5),ylim=(len(z)-.5,-.5))
        ax.set_xticks([0,1,2],['Mouse nt','Human nt','PTBP pp'],fontsize=8)
        ax.set_yticks([])
        ax.set_title('Exon and perturbation',weight='bold')
        for i,r in enumerate(z.itertuples()):
            p=pt.get(r.mouse_id,np.nan)
            for j,t in enumerate([r.ml,r.hl,'—' if pd.isna(p) else f'{p:+.1f}']):
                ax.text(j,i,str(t),ha='center',va='center',color=NAVY)
        save(pdf,fig)

studies={'Conserved_brain_cassettes':brain,'Terminal_exon_DTU':terminal,'Cardiac_TET_splicing':cardiac,'Perinatal_liver_splicing':liver}
if __name__=='__main__':
    for name in sys.argv[1:]:
        folder=ROOT/name
        def read(fname):
            return pd.read_table(folder/'source_data'/fname)
        with PdfPages(folder/'supplementary_figures.pdf',metadata={'Title':name.replace('_',' ')+' | Supplementary figures'}) as pdf:
            studies[name](read,pdf)
        print(name,flush=True)
