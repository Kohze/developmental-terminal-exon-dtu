"""Regenerate manuscript figures from the accompanying sample-level and event-level tables."""
from pathlib import Path
import json
import sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LogNorm
from matplotlib.lines import Line2D

BASE=Path('output/manuscripts')
NAVY,RED,GOLD,GREEN='#285871','#a74932','#c6903a','#548b7c'
plt.rcParams.update({'font.size':9,'font.family':'DejaVu Sans','axes.spines.right':False,'axes.spines.top':False,'svg.fonttype':'none','pdf.fonttype':42,'axes.titlelocation':'left','axes.titleweight':'bold'})
def setup(name):
    global folder,src,records
    folder=BASE/name;src=folder/'source_data';records=[]
def read(name):return pd.read_table(src/name)
def canvas(n=2,w=9,h=3.45):
    fig,ax=plt.subplots(1,n,figsize=(w,h),layout='constrained',squeeze=False)
    return fig,ax[0]
def save(fig,key,section,caption):
    for ext in ['pdf','svg']:fig.savefig(folder/(key+'.'+ext))
    plt.close(fig);records.append([key,section,caption])
def index():pd.DataFrame(records,columns=['file','section','caption']).to_csv(folder/'figures.tsv',sep='\t',index=False)
def dots(ax,xx,yy,col):
    ax.scatter(xx,yy,s=22,color=col,zorder=3)
def validation(study):
    d=read('independent_validation_counts.tsv');genes=['Pstk','Sidt2','Tmub2'] if study=='liver' else ['Svil','Mfn2']
    groups=['E15.5','P1'] if study=='liver' else ['WT','endothelial Tet2 KO']
    fig,axes=canvas(len(genes),9,3.55)
    for ax,g in zip(axes,genes):
        sub=d[(d.gene==g)&d.anchor.eq(15)]
        for j,key in enumerate(['left','right']):
            for i,grp in enumerate(groups):
                samples=sub[sub.group==grp].sort_values('run')
                v=samples[key].to_numpy();depth=samples[['DL','DR'][j]].to_numpy()
                off=(-.12 if j==0 else .12);x=i+off
                xx=x+np.linspace(-.045,.045,len(v));color=[NAVY,RED][j]
                for qualified in [True,False]:
                    mask=(depth>=20)==qualified
                    ax.scatter(xx[mask],v[mask],edgecolor=color,facecolor=color if qualified else 'white',s=24,zorder=3)
                ax.plot([x-.07,x+.07],[v.mean()]*2,color='black',lw=1.1)
        ax.set(title=g,ylim=(-4,104),xlim=(-.35,1.35),xticks=[0,1],xticklabels=groups if study=='liver' else ['WT','Endothelial KO'])
    axes[0].set_ylabel('Inclusion per anchor (%)');axes[-1].legend(handles=[Line2D([0],[0],ls='',marker='o',color=c,label=l) for c,l in [(NAVY,'Left'),(RED,'Right')]],loc='best',fontsize=8,frameon=False)
    save(fig,'independent_fragments','Purified-hepatocyte validation' if study=='liver' else 'Developmental scope','Independent junction counts in '+('E15.5 and P1 hepatocyte preparations.' if study=='liver' else 'adult mid-ventricular tissue after angiotensin-II treatment.')+' Each dot represents one library. Hollow points have fewer than 20 informative fragments at that anchor. Black bars show the mean of the three library percentages. Exact 15-base anchors were required on each side of the junction and all matched bases had Q ≥20. The two anchor estimates can share fragments.')
def conserved():
    setup('Conserved_brain_cassettes');d=read('orthologous_cassettes.tsv.gz')
    fig,(a,b)=canvas();t=d.groupby('case')[['zero']].agg(['sum','size'])
    for i,flag in enumerate([False,True]):
        s=d[d.case.eq(flag)];v=[((s.mc>0)&(s.hc>0)).mean(),((s.mc==0)^(s.hc==0)).mean(),s.zero.mean()]
        off=0
        for frac,c in zip(v,['#c8d6dd',GOLD,NAVY]):a.barh(i,100*frac,left=off,color=c);off+=100*frac
    a.set(yticks=[0,1],yticklabels=['Other (3,474)','Concordant (685)'],xlabel='Exon pairs (%)',title='A   Internal CpG states')
    a.legend(['Both carry CpG','One carries CpG','Neither'],fontsize=7,ncol=2,frameon=False,loc='upper center',bbox_to_anchor=(.5,-.2))
    labels=['1–30','31–60','61–120','121–240','>240']
    for flag,c,l in [(True,NAVY,'Concordant'),(False,RED,'Other')]:
        u=d[d.case.eq(flag)];b.plot(range(5),100*u.groupby(pd.cut(u.ml,[0,30,60,120,240,np.inf]),observed=True).zero.mean(),'o-',color=c,label=l)
    b.set(xticks=range(5),xticklabels=labels,ylabel='CpG-free in both species (%)',xlabel='Mouse cassette length (nt)',title='B   Dependence on length');b.legend(frameon=False)
    save(fig,'atlas_composition','Exon length and sequence composition','CpG states and the opportunity to contain an internal dinucleotide. Each atlas segment pair enters once. The length bins use mouse exon length; both reference sequences enter the CpG classification.')
    fig,(a,b)=canvas();std=read('standardized.tsv')
    for ax,ref,title in [(a,'all','A   All other pairs'),(b,'both_n','B   Both labelled n')]:
        u=std[std.reference==ref]
        ax.plot(range(3),100*u.observed,'o-',color=NAVY,label='Concordant');ax.plot(range(3),100*u.expected,'s--',color=RED,label='Standardized comparator')
        ax.set(xticks=range(3),xticklabels=['Mouse\nlength','Mouse\nlength + GC','Both species\nlength + GC'],ylabel='Doubly CpG-free (%)',title=title,ylim=(17,29));ax.legend(fontsize=8,frameon=False)
    save(fig,'matched_composition','Sensitivity to the comparison set','Concordant and standardized reference frequencies on shared strata. Each reference stratum contributes in proportion to the number of concordant exons it contains. The analysis retains a new common-support set for each matching rule.')
    fl=read('atlas_flank_summary.tsv');seq=read('atlas_sequences_and_flanks.tsv.gz');fig,(a,b)=canvas()
    f=fl[fl.group=='concordant_internal_zero'];a.plot(f.flank_nt,f.zero_both,'o-',c=NAVY);a.set(title='A   Exon and adjacent sequence',xlabel='Sequence included per flank (nt)',ylabel='Pairs still CpG-free in both species',ylim=(-6,187))
    for j,(sp,col) in enumerate([('mouse','mc'),('human','hc')]):
        for i,case in enumerate([False,True]):
            z=seq[seq.case.eq(case)];v=[100*z[col].eq(0).mean(),100*z[sp+'_shuffle_p_zero'].mean()];x=2*i+j*.7
            b.plot([x,x],v,color='.66');b.scatter(x,v[0],color=NAVY,marker='o');b.scatter(x,v[1],color=RED,marker='x')
    b.set(xticks=[0,.7,2,2.7],xticklabels=['Mouse','Human','Mouse','Human'],ylabel='CpG-free exons (%)',title='B   Within-species composition');b.set_xlabel('Other pairs                  Concordant pairs')
    b.legend(handles=[Line2D([0],[0],ls='',marker=m,color=c,label=l) for m,c,l in [('o',NAVY,'Observed'),('x',RED,'Permuted-base expectation')]],frameon=False,fontsize=7)
    save(fig,'flanking_context','How far does the CpG-free interval extend?','Sequence context of the primary atlas. A, exact counts among the 178 dual-negative concordant exons after extending both ends on each reference. B, observed fraction versus the analytical expectation after randomizing base order within each exon while preserving its exact counts of C, G and all other bases. Species are evaluated separately.')
    m=read('ptbp_events_crosswalk.tsv');m=m[m.case&m.zero].groupby(['mouse_id','gene']).agg(effect=('DeltaPSI.Ptbp1_2_vs_Ctrl','median'),peak=('US100&SE.Peaks','max')).reset_index().sort_values('effect').reset_index(drop=True)
    fig,(a,b)=canvas(2,9,3.8)
    for k,color,title in [(True,NAVY,'Peak present'),(False,GOLD,'No reported peak')]:
        u=m[m.peak.gt(0)==k];a.scatter(u.index,100*u.effect,color=color,s=15,label=title)
    r=m[m.gene.eq('Rock1')].iloc[0];a.annotate('Rock1',(r.name,100*r.effect),xytext=(-16,19),textcoords='offset points',arrowprops={'arrowstyle':'-','lw':.6})
    a.axhline(0,color='.65',lw=.8);a.set(title='A   Independent PTBP depletion',xlabel='CpG-free cassettes sorted by response',ylabel='Double knockdown Δ inclusion (pp)');a.legend(fontsize=7,frameon=False)
    cd=read('mouse_coding_context.tsv.gz');cd=cd[cd.case&cd.zero]
    nums=[len(cd),cd.transcripts.gt(0).sum(),cd.any_full_CDS.sum(),(cd.any_full_CDS&cd.divisible_by_three).sum()]
    b.barh(range(4),nums,color=[NAVY,GREEN,GREEN,GREEN]);b.set(yticks=range(4),yticklabels=['All dual-negative','Exact M21 exon','Fully coding model','Also length 3n'],xlabel='Number of mouse exons',title='B   Coding context');b.invert_yaxis()
    save(fig,'ptbp_crosswalk','Coding context and an independent splicing-factor perturbation','Matched loci from the published Neuro2a perturbation and GENCODE M21 annotation. Each point in A represents one distinct atlas cassette among those in the preselected PTBP result table. Multiple published contexts at identical bounds are summarized by their median. B shows sequential restrictions applied to the full 178-exon sequence set.')
    r=read('cpg_free_ortholog_encode_rank_changes.tsv');m=read('magi1_route_recheck.tsv');fig,(a,b)=canvas()
    rr=r[r.supported].groupby('gene').size().sort_values();a.barh(rr.index,rr,color=NAVY);a.set(xlabel='Supported tissue contrasts',title='A   Independent transcript rankings')
    pos=np.arange(len(m));bottom=np.zeros(len(m))
    for t,col in [('short',GOLD),('long33',GREEN),('long36',NAVY),('skip',RED)]:
        b.bar(pos,m[t],bottom=bottom,color=col,label=t);bottom+=m[t].to_numpy()
    b.set(xticks=pos,xticklabels=m.allele,ylabel='Assigned molecules',title='B   Magi1 haplotype-resolved routes');b.legend(frameon=False,ncol=2,fontsize=8)
    save(fig,'molecular_examples','Transcript and allele evidence','Independent observations in the original sequence-selected project panel. The transcript-ranking test covered 504 event–tissue contrasts. Magi1 counts distinguish the two haplotypes and alternative boundaries in one sampled setting. Haplotype counts describe structural compatibility.')
    index()
def cardiac():
    setup('Cardiac_TET_splicing');x=read('junction_effects_Tet2_3.tsv');y=read('junction_effects_Setd2.tsv')
    fig,ax=canvas()
    for a,z,title in zip(ax,[x,y],['A   Fetal Tet2/3 loss','B   Fetal Setd2 loss']):
        z=z[z.jointly_covered];h=z[['discovery_left','discovery_right']].mean(axis=1);v=z[['independent_left','independent_right']].mean(axis=1)
        a.scatter(h,v,s=12,c='#aab8bf');a.axhline(0,c='.7',lw=.8);a.axvline(0,c='.7',lw=.8)
        for g,c in [('Svil',NAVY),('Mfn2',RED)]:
            j=z.gene==g;a.scatter(h[j],v[j],c=c,s=26);a.annotate(g,(h[j].iloc[0],v[j].iloc[0]),xytext=(4,4),textcoords='offset points',fontsize=8)
        a.set(title=title,xlabel='Cultured Tet2 KD, mean change (pp)',ylabel='Independent mean change (pp)')
    save(fig,'catalogue_screen','Discovery and independent replication','Each point is a cassette with at least 20 informative reads on both boundaries in each relevant sample. Independent values are mean changes over the two genomic anchors. The labelled loci were selected in the discovery experiment.')
    ds=read('joint_depth_sensitivity.tsv');fig,(a,b)=canvas(2,9,3.35)
    for series,c,label in [('Tet2_3',NAVY,'Fetal Tet2/3'),('Setd2',RED,'Fetal Setd2')]:
        u=ds[ds.series.eq(series)];a.plot(u.floor,u.covered,'o-',color=c,label=label);b.plot(u.floor,u.rho,'o-',color=c,label=label)
    a.set(xlabel='Minimum reads per specimen and anchor',ylabel='Jointly measured cassettes',title='A   Coverage eligibility');a.legend(frameon=False,fontsize=8)
    b.axhline(0,color='.65',lw=.8);b.set(xlabel='Minimum reads per specimen and anchor',ylabel='Spearman correlation',title='B   Cross-study effect sizes',ylim=(-.4,.4))
    save(fig,'depth_checks','Depth sensitivity across the catalogue','The minimum is taken over both anchors and all relevant libraries in both experiments. Circles show repeated analyses of overlapping sets of exons as the coverage floor changes. The rank calculation treats the exon as the unit.')
    j=read('tet2_cardiac_responder_junctions.tsv');fig,axes=canvas();groups=[('GSE79883 cardiomyocytes','sh-control'),('GSE79883 cardiomyocytes','sh-TET2'),('Tet2/3 E12.5 heart','control'),('Tet2/3 E12.5 heart','KO')]
    for a,g in zip(axes,['Svil','Mfn2']):
        for i,(series,cond) in enumerate(groups):
            sub=j[(j.gene==g)&(j.study==series)&(j.condition==cond)].sort_values('run')
            for k,(key,col) in enumerate([('left_pct',NAVY),('right_pct',RED)]):
                v=sub[key];xpos=i+(-.12 if k==0 else .12);a.scatter(xpos+np.linspace(-.036,.036,len(v)),v,color=col,s=20);a.plot([xpos-.05,xpos+.05],[v.mean()]*2,c='black',lw=1)
        a.set(title=g,xticks=range(4),xticklabels=['Culture\ncontrol','Tet2\nKD','Fetal\ncontrol','Tet2/3\nloss'],ylabel='All-partner anchor usage (%)',ylim=(0,102))
    axes[-1].legend(handles=[Line2D([0],[0],ls='',marker='o',label=k,color=c) for k,c in [('Left',NAVY),('Right',RED)]],frameon=False,fontsize=8)
    save(fig,'fetal_anchors','Two splice outcomes with different strength of replication','Locus-level replication in cultured cells and whole fetal heart. Points represent individual libraries, colored by genomic anchor. Horizontal marks show group means. Two biological libraries per arm restrict the resolution of randomization tests.')
    z=read('mfn2_three_route_groups.tsv');p=read('mfn2_raw_heart_pacbio_summary.tsv');fig,(a,b)=canvas(2,9,3.55)
    zz=z[z.study=='SRP072881'].set_index('condition').loc[['E14.5','Neonatal','Adult','TAC']];bottom=np.zeros(len(zz))
    for k,c,name in [('long83_pct',NAVY,'83 nt'),('short66_pct',GOLD,'66 nt'),('direct_skip_pct',RED,'Skip'),('other_pct','#8f959a','Other')]:
        a.bar(range(len(zz)),zz[k],bottom=bottom,color=c,label=name);bottom+=zz[k].to_numpy()
    a.set(xticks=range(4),xticklabels=zz.index,ylabel='Right-anchor reads (%)',title='A   Cardiac reference conditions');a.legend(ncol=4,fontsize=7,frameon=False,loc='lower center',bbox_to_anchor=(.5,-.28))
    pp=p[p.flanks&p.route.isin(['long83','short66','skip'])];px=pp.pivot(index='route',columns='stage',values='reads').loc[['long83','short66','skip']]
    for i,(k,c) in enumerate([('embryonic',NAVY),('adult',RED)]):b.bar(np.arange(3)+.36*(i-.5),px[k],width=.33,color=c,label=k)
    b.set(xticks=range(3),xticklabels=['83 nt','66 nt','Skip'],ylabel='PacBio reads spanning both flanks',title='B   Direct structural support');b.legend(frameon=False,fontsize=8)
    save(fig,'leader_routes','An alternative acceptor at Mfn2','The shorter and longer included leader forms and the direct bypass are distinguishable at the upper-coordinate splice anchor. Each bar averages two libraries from one reference condition in the discovery series. TAC denotes transverse aortic constriction. Counts in the right panel come from one long-read library per age category.')
    fig,(a,b)=canvas(2,9,3.45);z=read('tet2_svil_mfn2_cardiomyocyte_5hmc.tsv').pivot_table(index=['gene','region','condition'],columns='mark',values='mean_zero_fill');z['signal']=z['5hmC']-z['INPUT_DNA']
    for i,g in enumerate(['Svil','Mfn2']):
        for k,r in enumerate(['exon','exon_plusminus250']):
            v=[z.loc[(g,r,c),'signal'] for c in ['sh-control','sh-TET2']];a.plot([i*2,i*2+1],v,'o-' if k==0 else 's--',color=[NAVY,RED][k],label=('Exon' if k==0 else '±250 nt') if i==0 else None)
    a.set(xticks=range(4),xticklabels=['Control','KD','Control','KD'],xlabel='Svil                        Mfn2',ylabel='5hmC enrichment minus input',title='A   Pooled regional mark');a.legend(frameon=False,fontsize=8)
    z=read('mfn2_cardiac_cell_type_routes.tsv');z=z[z.in_recount.eq(True)].dropna(subset=['combined_pct']);labels=z.cell_source.astype(str)+' '+z.age.astype(str)
    vals=z.assign(label=labels).groupby('label').combined_pct.mean().sort_values();b.barh(np.arange(len(vals)),vals,color=GREEN);b.set_yticks(range(len(vals)),[s.replace('cardiomyocyte','CM').replace('fibroblast','FB') for s in vals.index],fontsize=6);b.set(xlabel='Mfn2 included routes (%)',title='B   Cellular composition')
    save(fig,'cardiac_context','RNA regulator and chromatin evidence','Enrichment was measured in pooled immunoprecipitation and input tracks. Cardiac cell preparations differ in inclusion of the two Mfn2 leader forms. CM, cardiomyocyte. FB, fibroblast. Neither panel measures the action of hydroxymethylation within a single cell.')
    if (src/'independent_validation_counts.tsv').exists():
        expr=read('adult_expression_specimens.tsv');ct=read('independent_validation_counts.tsv');ct=ct[ct.anchor==15]
        fig,axes=canvas(2,9,3.55)
        for ax,g in zip(axes,['Svil','Mfn2']):
            v=ct[ct.gene==g].merge(expr[['run',g]],on='run',validate='one_to_one')
            for gp,color,label in [('WT',NAVY,'WT'),('endothelial Tet2 KO',RED,'Endothelial KO')]:
                u=v[v.group==gp];ax.scatter(u[g],u[['DL','DR']].min(axis=1),color=color,s=32,label=label)
            ax.axhline(20,color='.63',ls='--',lw=1);ax.set(title=g,xlabel='Deposited gene abundance (TPM)',ylabel='Smaller informative junction depth')
        axes[-1].legend(frameon=False,fontsize=8)
        save(fig,'adult_abundance','Gene abundance in the adult remodeling cohort','Each point is a deposited ventricular library, identified in both the raw archive and the expression table. The line marks the minimum required depth. Abundance is quantified across the full gene, while depth refers only to the smaller denominator at the two focal anchors.')
        validation('cardiac')
    index()
def liver():
    setup('Perinatal_liver_splicing');t=read('independent_birth_all_routes_tests.tsv.gz');v=read('independent_birth_leads_encode_validation.tsv');genes=['Pstk','Sidt2','Tmub2']
    fig,(a,b)=canvas();t=t[t.eligible];a.scatter(t.all_left_delta,t.all_right_delta,s=9,c='#b6c1c5',alpha=.6)
    for g,c in zip(genes,[NAVY,RED,GREEN]):
        focal=v[v.gene==g].event.iloc[0];r=t[t.event==focal].iloc[0];a.scatter(r.all_left_delta,r.all_right_delta,c=c);a.annotate(g,(r.all_left_delta,r.all_right_delta),xytext=(3,4),textcoords='offset points',fontsize=8)
    a.axhline(0,c='.7',lw=.8);a.axvline(0,c='.7',lw=.8);a.set(title='A   Whole-liver discovery',xlabel='Left-anchor change (pp)',ylabel='Right-anchor change (pp)')
    for i,g in enumerate(genes):
        q=v[v.gene==g].set_index('first');rows=[(q.iloc[0].all_left_delta,q.iloc[0].all_right_delta)]+[(q.loc[k].left_delta,q.loc[k].right_delta) for k in ['embryonic 16.5 days','embryonic 18 days']]
        for j,(y1,y2) in enumerate(rows):
            x=i+(j-1)*.19;b.plot([x,x],[y1,y2],color=[NAVY,RED,GREEN][j]);b.plot(x,y1,'o',color=[NAVY,RED,GREEN][j],ms=4);b.plot(x,y2,'s',color=[NAVY,RED,GREEN][j],ms=4)
    b.set(xticks=range(3),xticklabels=genes,ylabel='Change at both anchors (pp)',title='B   Independent tissue series',ylim=(0,55));b.legend(handles=[Line2D([0],[0],c=c,label=l) for c,l in [(NAVY,'Day −2'),(RED,'E16.5'),(GREEN,'E18')]],ncol=3,fontsize=7,frameon=False)
    save(fig,'liver_discovery','Whole-liver discovery and replication','Discovery uses all competing partners at each external anchor. The replication series compares two embryonic time points with the same two P0 specimens. In panel B circles and squares denote left and right anchors, respectively. All differences are later minus earlier.')
    pair=read('paired_junction_and_transcript_usage.tsv');fig,axes=canvas(3,9.3,3.35);stages=['embryonic 16.5 days','embryonic 18 days','postnatal 0 days']
    for ax,g in zip(axes,genes):
        q=pair[pair.gene==g].groupby('stage')[['left','right','model_inclusion_pct']].mean().loc[stages]
        for k,col,mark,lab in [('left',NAVY,'o','Left junction'),('right',RED,'s','Right junction'),('model_inclusion_pct',GREEN,'^','Model share')]:ax.plot(range(3),q[k],mark+'-',color=col,lw=1.3,ms=4,label=lab)
        ax.set(title=g,xticks=range(3),xticklabels=['E16.5','E18','P0'],ylim=(0,102))
    axes[0].set_ylabel('Inclusion (%)');axes[-1].legend(fontsize=7,frameon=False)
    save(fig,'liver_model_usage','Differential transcript usage in the same six ENCODE specimens','Direct junction fractions and the fraction of compatible transcript TPM assigned to inclusion. Points are means of the same two biological libraries per stage. Model shares omit unclassified transcripts from their denominator. Full-gene leader identity is reported separately.')
    post=read('postnatal_trajectory_means.tsv');fig,axes=canvas(3,9.3,3.35)
    for ax,g in zip(axes,genes):
        u=post[post.gene==g].sort_values('day')
        for side,color,marker in [('left',NAVY,'o'),('right',RED,'s')]:
            ax.fill_between(u.day,u[side+'_min'],u[side+'_max'],color=color,alpha=.12)
            ax.plot(u.day,u[side],marker+'-',color=color,ms=3,lw=1)
        ax.axvline(0,c='.65',lw=.8);ax.set(xscale='symlog',xticks=[-2,0,3,10,30,60],xticklabels=['−2','0','3','10','30','60'],ylim=(0,103),title=g,xlabel='Day relative to birth')
    axes[0].set_ylabel('Whole-liver inclusion (%)')
    save(fig,'postnatal_course','Persistence through postnatal maturation','Mean usage of the lower-coordinate (blue circles) and higher-coordinate (red squares) boundaries in three whole-liver libraries at each of 12 ages. Shading spans the three specimen percentages. The horizontal axis expands the perinatal interval.')
    x=read('prenatal_sorted_junctions.tsv');age=x.age.str[1:].astype(float);fig,axes=canvas(3,9.3,3.25)
    for a,g in zip(axes,genes):
        den=x[[g+'A',g+'B']].min(axis=1)
        for tag,tot,c,marker in [('L','A',NAVY,'o'),('R','B',RED,'s')]:
            values=100*x[g+tag]/x[g+tot];m=values.groupby(age).mean();a.plot(m.index,m.values,marker+'-',color=c,ms=4,lw=1.2)
            low=den.groupby(age).min()<20;a.scatter(m.index[low],m[low],marker=marker,edgecolor=c,facecolor='white',s=18,zorder=3)
        a.set(title=g,xticks=[10.5,12.5,14.5,16.5,18.5],xlabel='Embryonic day',ylim=(-3,104))
    axes[0].set_ylabel('Mean inclusion per anchor (%)')
    save(fig,'prenatal_lineage','Prenatal cell-resolved trajectories','Two DLK-positive bulk hepatic libraries per age. The blue circles and red squares mark the two all-partner anchor estimates. Hollow symbols identify ages where at least one of the four specimen–anchor denominators was below 20.')
    z=read('published_cell_fractions.tsv').set_index('gene');fig,axes=canvas()
    for a,g in zip(axes,['Sidt2','Tmub2']):
        for c,(key,col) in enumerate([('liver',NAVY),('hepatocyte',RED),('NPC',GREEN)]):
            a.plot([0,1],[z.loc[g,key+'_P0'],z.loc[g,key+'_adult']],'o-',color=col,label=key)
        a.set(title=g,xlim=(-.2,1.2),xticks=[0,1],xticklabels=['P0','Adult'],ylim=(0,100),ylabel='Published inclusion (%)')
    axes[-1].legend(fontsize=8,frameon=False)
    save(fig,'prior_compartments','Exact exon identity changes the novelty assessment','Previously reported cell-resolved measurements for the exact cassette sequences, from Bhate et al., Supplementary Data 2 and 3. NPC, nonparenchymal cells. These P0-to-adult comparisons span a different interval from the birth cohorts.')
    lr=read('liver_long_read_counts.tsv');fig,axes=canvas(2,9,3.35)
    for ax,stage in zip(axes,['embryonic','adult']):
        z=lr[lr.stage==stage].pivot_table(index='gene',columns='route',values='reads',aggfunc='sum').reindex(genes).fillna(0)
        for k,route,c in [(0,'both inclusion junctions',NAVY),(1,'skip',RED)]:
            v=z[route];xs=np.arange(3)+.34*(k-.5);ax.bar(xs,v,width=.32,color=c,label='Paired inclusion edges' if k==0 else 'Direct bypass')
            for pos,y in zip(xs,v):ax.text(pos,y+.5,str(int(y)),ha='center',fontsize=8)
        ax.set(xticks=range(3),xticklabels=genes,title=stage.capitalize()+' liver',ylim=(0,46),ylabel='Accepted PacBio reads')
    axes[-1].legend(frameon=False,fontsize=7)
    save(fig,'liver_molecule_paths','Structural support from individual liver RNAs','Single-library evidence in embryonic and adult liver. Inclusion requires both exon edges on one molecule, in the expected orientation and spacing. Read zeros include unobserved, potentially expressed routes. Different capture requirements and one library per stage preclude an age-effect test.')
    mk=read('purified_marker_CPM.tsv').set_index('Unnamed: 0');fig,(a,b)=canvas();m=mk.loc[['Alb','Afp','Dlk1','Pecam1','Ptprc','Col1a1']];early=m.iloc[:,:3].median(axis=1);late=m.iloc[:,3:].median(axis=1)
    for i,g in enumerate(m.index):a.plot([early[g],late[g]],[i,i],c='.7');a.scatter(early[g],i,c=NAVY,s=21);a.scatter(late[g],i,c=RED,s=21)
    a.set(xscale='log',xlabel='Median counts per million',yticks=range(len(m)),yticklabels=m.index,title='A   Cell preparation markers')
    for i,g in enumerate(genes):
        b.scatter(np.array([0,1,2])*.05+i-.13,mk.loc[g].iloc[:3],c=NAVY,s=20);b.scatter(np.array([0,1,2])*.05+i+.04,mk.loc[g].iloc[3:],c=RED,s=20)
    b.set(xticks=range(3),xticklabels=genes,ylabel='Gene counts per million',title='B   Focal-gene abundance');b.legend(handles=[Line2D([0],[0],ls='',marker='o',c=c,label=l) for c,l in [(NAVY,'E15.5'),(RED,'P1')]],frameon=False)
    save(fig,'purified_expression','Purified-hepatocyte validation','Expression context in the three preparations per stage. The fetal and neonatal gates use different sorting-antibody panels. Expression differences alone cannot assign a splice route or quantify residual cell fractions.')
    if (src/'independent_validation_counts.tsv').exists():validation('liver')
    index()
def terminal():
    setup('Terminal_exon_DTU')
    w=read('adjacent_stage_changes.tsv');bt=read('encode_phased_reads.tsv');ann=read('all_annotated_combinations.tsv')
    m=read('configurations.tsv').query('id<17').set_index('id');names=[('Adgrl2 A' if k==3 else 'Adgrl2 B' if k==4 else row.gene) for k,row in m.iterrows()]
    raw=(src/'bulk_tissue_sensitivity.log').read_text(encoding='utf-16')
    tests=[json.loads(l[10:]) for l in raw.splitlines() if l.startswith('COHORTDTU')]
    pd.DataFrame(tests).to_json(src/'tissue_bootstrap.json',orient='records',indent=2)
    fig,(a,b)=canvas(2,9,4.4)
    for i,z in enumerate(tests):
        a.plot([z['tissue_boot_low'][0],z['tissue_boot_hi'][0]],[i,i],color=NAVY,lw=2);a.scatter(z['rho'][0],i,c=RED,s=22)
    a.axvline(0,c='.65',ls='--',lw=1);a.set(yticks=range(len(tests)),yticklabels=[names[z['id']] for z in tests],xlabel='End-ratio Spearman correlation',title='A   Tissue-cluster resampling');a.invert_yaxis()
    z=w[w.g=='Sema6a'];b.scatter(z.end,z.share,c=NAVY,s=19);b.axhline(0,c='.7',lw=.8);b.axvline(0,c='.7',lw=.8);b.set(xlabel='Change in extended / common coverage',ylabel='Change in longer-model share (pp)',title='B   Sema6a across adjacent stages')
    save(fig,'bulk_changes','End coverage and internal junctions across developmental transitions','Bulk RNA changes across developmental intervals. Left, end-ratio coefficients with percentile intervals from 2,500 resamples of whole tissues, for loci with at least six tissues. Right, each dot is one of 23 Sema6a contrasts in seven tissues.')
    cx=read('visual_cortex_molecules.tsv');x=cx.query('configuration<17 and radius==50 and PAS_required==1');g=x.groupby(['gene','route']).molecules.sum().unstack(fill_value=0)
    fig,(a,b)=canvas(2,9,3.7)
    pos=np.arange(len(g))
    assert (g[['include','skip']]>0).all().all()
    for i,k in enumerate(['include','skip']):
        a.scatter(g[k],pos+(-.13 if i==0 else .13),marker=['o','^'][i],s=22,color=[NAVY,RED][i],label=k)
    a.set_xscale('log');a.set(yticks=pos,yticklabels=g.index,xlabel='Proximal molecules (log scale)',title='A   Visual cortex, 50 nt');a.legend(frameon=False,fontsize=8)
    cc=cx[cx.configuration.lt(17)&cx.radius.eq(50)&cx.PAS_required.eq(1)&cx.gene.eq('G3bp2')].pivot_table(index=['age','specimen'],columns='route',values='molecules',aggfunc='sum').reset_index()
    depth=cc.include+cc.skip
    percent=100*cc.include/depth
    for pos,(frac,total) in enumerate(zip(percent,depth)):
        b.plot(pos,frac,'o',color=NAVY,ms=4)
        b.annotate(f'{int(total):,}',(pos,frac),xytext=(0,5),textcoords='offset points',ha='center',fontsize=6)
    for stop in np.flatnonzero(cc.age.values[1:]!=cc.age.values[:-1])+.5:
        b.axvline(stop,color='#d6dfe3',lw=.6,zorder=0)
    b.set(xticks=np.arange(len(cc)),xticklabels=[f'{r.age}\n{r.specimen}' for r in cc.itertuples()],xlim=(-.55,len(cc)-.45),ylabel='Inclusion among proximal UMIs (%)',ylim=(0,101),title='B   G3bp2 by age and specimen')
    save(fig,'cortical_molecules','Molecular phasing in developing visual cortex','Cortical molecules passing the common-exon, exact-junction, assigned polyadenylation-site and barcode/UMI filters. a, pooled proximal molecule counts on a logarithmic axis. b, inclusion among qualifying proximal G3bp2 molecules in each age–specimen library. Labels give each library’s total inclusion plus bypass molecules. Two specimens were measured per age.')
    filtered=bt[bt['filter'].eq('all')&bt.configuration.lt(17)]
    matrix=np.zeros((17,4));routes=[('short','include'),('short','skip'),('long','include'),('long','skip')]
    for (k,t,r),count in filtered.groupby(['configuration','terminal','route']).reads.sum().items():matrix[k,routes.index((t,r))]=count
    fig,ax=plt.subplots(figsize=(7.1,6.1),layout='constrained')
    im=ax.imshow(np.log10(matrix+1),aspect='auto',cmap='Blues');ax.set_yticks(range(17),names);ax.set_xticks(range(4),['Proximal\ninclusion','Proximal\nskip','Distal\ninclusion','Distal\nskip'])
    for k in range(17):
        for j,(t,r) in enumerate(routes):
            annotated=((ann.configuration==k)&(ann.radius==50)&(ann.terminal==t)&(ann.route==r)).any()
            ax.text(j,k,str(int(matrix[k,j]))+(' *' if annotated else ''),ha='center',va='center',fontsize=8,color='white' if matrix[k,j]>=200 else '#152833')
    ax.set_title('Read counts at both termini across the primary catalogue');fig.colorbar(im,ax=ax,label='log10(reads + 1)',shrink=.6)
    save(fig,'annotated_reads','Annotation dependence at G3bp2','Exact splice-route and aligned-end combinations in the 12 ENCODE alignments. Asterisk, a matching route and terminal boundary in any same-gene GENCODE M21 model at 50 nt tolerance. Zeros pool all eligible libraries and indicate no accepted read.')
    st=read('phased_support_summary.tsv')
    fig,(a,b)=plt.subplots(1,2,figsize=(8,5.2),layout='constrained',gridspec_kw={'width_ratios':[.84,1.3]})
    for k,color,title in [('pooled_four',NAVY,'Pooled files'),('one_file_four',RED,'In ≥1 file'),('two_files_four',GREEN,'In ≥2 files')]:
        a.plot(st.min_reads,st[k],'o-',color=color,label=title,ms=3)
    a.set(xscale='log',xticks=st.min_reads,xticklabels=st.min_reads,ylim=(-.2,6.6),ylabel='Configurations with all four combinations',xlabel='Minimum reads per combination (log scale)',title='A   Support at increasing depth')
    a.legend(fontsize=6,frameon=False,loc='center right')
    margins=read('phasing_margin_sensitivity.tsv').query('threshold==5')
    files=read('G3bp2_by_file.tsv').sort_values(['tissue','experiment','file']).reset_index(drop=True)
    order=margins.groupby('configuration')[['observed','feasible']].sum().sort_values(['observed','feasible'],ascending=False,kind='stable').index
    grid=pd.MultiIndex.from_product([order,files.file],names=['configuration','file'])
    cells=margins.set_index(['configuration','file']).loc[grid]
    assert len(cells)==204 and cells.index.is_unique and (cells.observed<=cells.feasible).all()
    yy,xx=np.indices((len(order),len(files)))
    categories=[(~cells.feasible,'s','#c1cccf','Insufficient depth'),(cells.feasible & ~cells.observed,'o',RED,'Feasible, below cutoff'),(cells.observed,'D',NAVY,'Met cutoff')]
    for selected,shape,color,label in categories:
        mask=selected.to_numpy()
        b.scatter(xx.ravel()[mask],yy.ravel()[mask],marker=shape,color=color,s=15,linewidths=0,label=f'{label} ({mask.sum()})')
    hip=files.tissue.eq('hippocampus').sum()
    b.axvline(hip-.5,color='#84969b',lw=.6)
    for group,entries in files.groupby('tissue',sort=False):
        b.text(entries.index.to_numpy().mean(),-1.05,'Hippocampus' if group=='hippocampus' else 'Gastrocnemius',ha='center',size=6)
    b.set(yticks=range(len(order)),yticklabels=[names[k] for k in order],xticks=range(len(files)),xticklabels=files.file.str.removeprefix('ENCFF'),ylim=(len(order)-.5,-1.7),xlim=(-.5,len(files)-.5),title='B   Five reads per combination',xlabel='ENCODE file (ENCFF prefix omitted)')
    b.tick_params(length=0,axis='both',labelsize=6)
    b.tick_params(axis='x',labelrotation=50)
    b.spines[['left','bottom']].set_visible(False)
    b.legend(fontsize=6,loc='upper center',bbox_to_anchor=(.5,-.17),ncol=2,frameon=False,columnspacing=.8,handletextpad=.3)
    save(fig,'support_threshold','Sensitivity to the number of supporting reads','a, configurations with all four combinations after pooling or within files at each tested threshold. b, each symbol is one configuration in one ENCODE file. At five reads per combination, 188 of 204 pairs had insufficient marginal depth, six had adequate margins but fell below the cutoff, and ten met it. All ten were G3bp2. Adequate margins mean that the observed totals at each end and on each splice route could accommodate the cutoff.')
    g=filtered[filtered.gene=='G3bp2'].pivot_table(index=['file','experiment'],columns=['terminal','route'],values='reads',aggfunc='sum')
    fig,(a,b)=canvas(2,9,3.9);colors=[]
    for i,((fid,exp),row) in enumerate(g.iterrows()):
        tissue='Hippocampus' if any(x in exp for x in ('ENCSR214HSG','ENCSR926OGQ')) else 'Gastrocnemius'
        color=RED if tissue=='Hippocampus' else NAVY
        y=[100*row[t,'include']/(row[t,'include']+row[t,'skip']) for t in ['short','long']]
        a.plot([0,1],y,'o-',color=color,alpha=.72,ms=3)
    a.set(xticks=[0,1],xticklabels=['Proximal','Distal'],xlim=(-.2,1.2),ylim=(0,105),ylabel='Cassette inclusion (%)',title='A   G3bp2 in individual files')
    a.legend(handles=[Line2D([0],[0],color=c,label=s) for c,s in [(NAVY,'Gastrocnemius'),(RED,'Hippocampus')]],frameon=False,fontsize=8)
    fit=read('G3bp2_stratified_sensitivity.tsv').set_index('subset')
    estimates=[(fit.loc['all','pooled_OR'],None,None)]+[tuple(fit.loc[k,['file_stratified_OR','lower','upper']]) for k in ['all','muscle','hippocampus']]
    for i,(pt,lo,hi) in enumerate(estimates):
        if lo:b.plot([lo,hi],[i,i],c=NAVY,lw=2)
        b.scatter(pt,i,c=RED if i==0 else NAVY)
    b.axvline(1,c='.6',ls='--');b.set(xscale='log',yticks=range(4),yticklabels=['All reads pooled','File-stratified','Muscle files','Hippocampal files'],xlabel='Distal vs proximal inclusion odds ratio',title='B   Tissue and library composition');b.set_xticks([.5,.75,1,1.5],['0.50','0.75','1.00','1.50']);b.invert_yaxis()
    save(fig,'g3bp2_phase','Independent long-read alignments resolve combinations in individual libraries','Both splice routes occur at both termini in every file. The odds-ratio intervals are conditional read-level intervals after stratifying by file. The unadjusted pooled value is shown for comparison.')
    # In the two-edition package this script draws only part of the expanded set.
    if not (folder/'expanded_figures.tsv').exists():
        index()


if __name__=='__main__':
    methods={'conserved':conserved,'cardiac':cardiac,'terminal':terminal,'liver':liver}
    for key in sys.argv[1:] or methods:methods[key]()

