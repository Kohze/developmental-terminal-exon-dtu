"""Reviewer sensitivity checks from deposited event- and specimen-level measurements."""
from itertools import combinations,product
from pathlib import Path
import numpy as np
import pandas as pd
import sys

BASE=next(p/'output/manuscripts' for p in Path(__file__).resolve().parents if (p/'output/manuscripts').is_dir())
def directory(name):return BASE/name/'source_data'

def write(frame,folder,file):
    frame.to_csv(folder/file,sep='\t',index=False,float_format='%.8g')

def terminal():
    p=directory('Terminal_exon_DTU')
    counts=pd.read_table(p/'encode_phased_reads.tsv')
    sel=counts[counts['filter'].eq('all') & counts.configuration.lt(17)]
    names=pd.read_table(p/'configurations.tsv').set_index('id').gene
    rows=[]
    cube=sel.groupby(['configuration','file','terminal','route']).reads.sum()
    files=sorted(counts.file.unique())
    assert len(files)==12
    for cid,file in product(range(17),files):
        n=np.array([[cube.get((cid,file,end,route),0) for route in ['include','skip']] for end in ['short','long']])
        # With fixed margins, n_11 ranges over an integer interval. Any feasible table
        # can reserve k in all four cells iff all four margins are at least 2k.
        max_floor=min(*n.sum(axis=0),*n.sum(axis=1))//2
        for k in (1,3,5,10):
            rows.append([cid,names[cid],file,k,n.sum(),max_floor,int(n.min()),max_floor>=k,n.min()>=k])
    out=pd.DataFrame(rows,columns=['configuration','gene','file','threshold','reads','largest_possible_minimum','observed_minimum','feasible','observed'])
    write(out,p,'phasing_margin_sensitivity.tsv')
    print(out[out.threshold.eq(5)].groupby('gene')[['feasible','observed']].sum().to_string())

def brain():
    p=directory('Conserved_brain_cassettes')
    d=pd.read_table(p/'ptbp_events_crosswalk.tsv').query('case')
    keys=['mouse_id','gene','zero','mouse_pattern.brain']
    assert d.groupby('mouse_id').size().size==d[keys].drop_duplicates().shape[0]
    z=d.groupby(keys,as_index=False)['DeltaPSI.Ptbp1_2_vs_Ctrl'].median()
    z['aligned_pp']=100*z['DeltaPSI.Ptbp1_2_vs_Ctrl']*z['mouse_pattern.brain'].map({'u':1,'d':-1})
    assert z.aligned_pp.notna().all()
    write(z,p,'ptbp_developmental_direction.tsv')
    print(z.groupby('zero').aligned_pp.agg(['count','median',lambda v:(v>0).sum(),lambda v:(v>=10).sum()]))
    print(z.groupby(['zero','mouse_pattern.brain']).aligned_pp.agg(['size','median']))

def heart():
    p=directory('Cardiac_TET_splicing')
    z=pd.read_table(p/'discovery_candidates_by_library.tsv')
    rows=[]
    for (gene,study),d in z.groupby(['gene','study']):
        v=d[['L','R']].to_numpy()/d[['DL','DR']].replace(0,np.nan).to_numpy()*100
        ctrl=v[d.condition.eq('control')];pert=v[d.condition.eq('perturbation')]
        assert len(ctrl)==len(pert)==2
        for i,c in enumerate(ctrl):
            for j,t in enumerate(pert):
                rows.append([gene,study,i+1,j+1,*(t-c)])
    out=pd.DataFrame(rows,columns=['gene','study','control_index','perturbation_index','left_pp','right_pp'])
    write(out,p,'single_library_contrasts.tsv')
    print(out[out.gene.isin(['Svil','Mfn2'])].groupby(['gene','study'])[['left_pp','right_pp']].agg(['min','max']).round(2))

def liver():
    p=directory('Perinatal_liver_splicing')
    z=pd.read_table(p/'independent_validation_counts.tsv')
    # Preserve the three nominated events and apply the same P1 labels across events.
    # This joint directional endpoint is retrospective and descriptive.
    rows=[]
    for anchor,d in z.groupby('anchor'):
        obs=d.pivot(index='run',columns='gene',values=['left','right'])
        assert obs.shape==(6,6) and obs.notna().all().all()
        group=d.groupby('run').group.first().reindex(obs.index)
        for indices in combinations(range(6),3):
            subset=np.isin(range(6),indices)
            delta=obs[subset].mean()-obs[~subset].mean()
            rows.append([anchor,','.join(obs.index[subset]),(subset==group.eq('P1')).all(),delta.min(),delta.mean(),sum(delta>0)])
    out=pd.DataFrame(rows,columns=['anchor_nt','assigned_P1','observed','minimum_six_changes_pp','average_six_changes_pp','positive_boundaries'])
    write(out,p,'joint_hepatocyte_randomizations.tsv')
    for anchor,d in out.groupby('anchor_nt'):
        v=d[d.observed].iloc[0]
        print(anchor,v.minimum_six_changes_pp,v.average_six_changes_pp,(d.minimum_six_changes_pp>=v.minimum_six_changes_pp-1e-8).sum(),(d.average_six_changes_pp>=v.average_six_changes_pp-1e-8).sum())

if __name__=='__main__':
    studies={'terminal':terminal,'brain':brain,'heart':heart,'liver':liver}
    for key in sys.argv[1:] or studies:
        studies[key]()
