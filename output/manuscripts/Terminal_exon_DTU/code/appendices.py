"""Produce typesettable evidence tables using the exact rows deposited with each study."""
from pathlib import Path
import sys
import pandas as pd
import numpy as np
B=Path('output/manuscripts')
def read(name):return pd.read_table(source/name)
def section(heading,text,df,headers):
    assert len(df.columns)==len(headers)
    out.extend(['## '+heading,text,df.set_axis(headers,axis=1).to_markdown(index=False,floatfmt='.2f',missingval='—')])
def conservation():
    f=read('standardized.tsv')
    z=f.copy();z[['observed','expected','difference']]*=100
    section('Common support and standardization','Each row uses the concordant case distribution within the strata shared with its comparator. The observed denominator can change across rows.',z,['Reference','Matching variables','Cases','Controls','Observed (%)','Expected (%)','Difference (pp)'])
    fl=read('atlas_flank_summary.tsv');section('CpGs within symmetric sequence windows','The window contains the entire cassette plus the specified number of bases on each side. All 4,159 reference pairs entered the flank check.',fl,['Group','Flank (nt)','Pairs','Neither carries CpG','At least one lacks CpG'])
    m=read('cpg_free_ortholog_encode_rank_changes.tsv');m=m[m.supported]
    section('Dominant transcript exchanges in the targeted subset','Rows passed the transcript-ranking and two-junction criteria in individual tissue transitions. Multiple rows from a gene describe different transitions.',m[['gene','tissue','early','late','min_junction_depth','left_change','right_change']],['Gene','Tissue','Earlier','Later','Min depth','Left change (pp)','Right change (pp)'])
    m=read('ptbp_events_crosswalk.tsv');m=m[m.case&m.zero].copy();m['pp']=100*m['DeltaPSI.Ptbp1_2_vs_Ctrl']
    section('Published PTBP depletion at coordinate-matched exons','All 44 published splice contexts mapping to 42 dual-negative concordant exons. An identical atlas ID may have distinct flanking splice partners in the original study. Peaks count the published upstream 100-nt or cassette CLIP category.',m[['gene','mouse_id','human_id','pp','US100&SE.Peaks']],['Gene','Mouse exon','Human exon','Double KD Δ (pp)','CLIP peak count'])
    d=read('atlas_sequences_and_flanks.tsv.gz').merge(read('mouse_coding_context.tsv.gz')[['mouse_id','genes']],on='mouse_id',validate='one_to_one');d=d[d.case&d.zero].copy();d['genes']=d.genes.fillna('—')
    for sp in ('mouse','human'):
        d[sp+' region']=d[sp+'_chr'].astype(str)+':'+d[sp+'_start'].astype(str)+'–'+d[sp+'_stop'].astype(str)
    d['Flank']=d.apply(lambda r:max(k for k in (0,10,25,50,100,250) if r['mouse_cpg_pm'+str(k)]==0 and r['human_cpg_pm'+str(k)]==0),axis=1)
    section('Inventory of all 178 concordant dual-negative pairs','Reference coordinates are one-based and inclusive. U and D indicate the atlas developmental inclusion pattern in both species. The final column gives the widest tested symmetric flank that retains zero CpGs in both species.',d.sort_values(['Flank','mouse_id'],ascending=[False,True])[['genes','mouse_id','mouse region','human_id','human region','mouse_pattern.brain','Flank']],['Gene','Mouse ID','GRCm38 interval','Human ID','GRCh37 interval','Pattern','Flank (nt)'])
def cardiac():
    x=read('junction_effects_Tet2_3.tsv');z=x[x.jointly_covered].copy()
    section('All events measurable in both cardiac TET series','Units are percentage-point changes in mean library inclusion. Discovery compares sh-Tet2 and sh-control. The independent measurement compares Tet2/3-deficient and control fetal heart. Full coordinates and all 1,107 screened entries are in the electronic source table.',z.sort_values(['discovery_selected','gene'],ascending=[False,True])[['gene','discovery_selected','discovery_left','discovery_right','independent_left','independent_right','independent_min_depth']],['Gene','Nominated','KD left','KD right','Fetal left','Fetal right','Fetal min depth'])
    z=read('joint_depth_sensitivity.tsv');section('Dependence on minimum depth','The effect count requires all four differences to have the same sign and to exceed the stated magnitude. Replicate separation is applied separately in the main discovery-conditioned test.',z,['Comparison','Depth floor','Both covered','Rank correlation','Four ≥10 pp','Four ≥15 pp'])
    j=read('tet2_cardiac_responder_junctions.tsv')
    section('Counts at the two focal cassettes','Inclusion and the all-partner denominator are tabulated separately for each anchor. The same bypass can contribute to both denominators.',j[['gene','condition','run','left_inc','left_total','right_inc','right_total','direct_skip']],['Gene','Condition','Library','Left incl.','Left total','Right incl.','Right total','Bypass'])
    h=read('svil_human_protein_match.tsv')
    section('Svil cassette translation and current human isoforms','The search used the 31 complete codons inside the mouse exon. Every contiguous 31-residue window in each reviewed human RefSeq protein was compared, retaining the best number of identities. A weak best match in isoform 1 is reported for completeness.',h[['accession','isoform','length','max_identical','ties','start','end']],['Human RefSeq','Isoform','Length','Identical of 31','Ties','First aa','Last aa'])
    r=read('mfn2_three_route_groups.tsv')
    section('Mfn2 acceptor usage across cardiac preparations','Rows report mean percentages within each study and condition. The 83- and 66-nt leaders share the lower-coordinate junction. The higher-coordinate junction distinguishes the acceptors.',r[['study','condition','n','min_depth','long83_pct','short66_pct','direct_skip_pct','other_pct']],['Series','Condition','N','Min depth','83 nt (%)','66 nt (%)','Skip (%)','Other (%)'])
    e=read('adult_expression_specimens.tsv')
    section('Adult ventricular gene expression and RNA composition','The deposited TPM columns were matched to raw run accessions by independent GEO sample metadata. Mitochondrial percentage is the fraction of assigned gene counts at symbols beginning mt-.',e[['run','column','group','Svil','Mfn2','Tet2','mitochondrial_pct']],['Raw run','Column','Group','Svil TPM','Mfn2 TPM','Tet2 TPM','Mitochondrial (%)'])
    validation()
def terminal():
    x=read('encode_phased_reads.tsv');x=x[(x['filter']=='all')&(x.configuration<17)]
    z=x.pivot_table(index=['configuration','gene','file'],columns=['terminal','route'],values='reads',aggfunc='sum',fill_value=0)
    z=z.reindex(columns=[('short','include'),('short','skip'),('long','include'),('long','skip')],fill_value=0);z.columns=['si','ss','li','ls'];z=z.reset_index()
    allfour=z.groupby(['configuration','gene'])[['si','ss','li','ls']].sum().min(axis=1).gt(0);ids=allfour[allfour].index.get_level_values(0)
    files=read('encode_bam_manifest.tsv').file
    genes=read('configurations.tsv').set_index('id').gene
    rows=[]
    for k in ids:
        z1=z[z.configuration==k].set_index('file')[['si','ss','li','ls']].reindex(files,fill_value=0)
        for fid,count in z1.iterrows():rows.append([genes.loc[k],fid,*count.astype(int)])
    section('File-level evidence at six configurations with all four combinations','All 12 files are shown per configuration. Primary alignments had to match the local splice chain, the shared terminal-exon boundary and the mapped end. A zero is an observed absence under these rules.',pd.DataFrame(rows),['Gene','ENCODE file','Proximal incl.','Proximal skip','Distal incl.','Distal skip'])
    t=read('phased_support_summary.tsv')
    section('Support thresholds for the four combinations','Each criterion applies to the least-supported route–end combination. The denominators are 17 configurations and 12 files.',t,['Minimum per cell','Pooled','≥1 file','≥2 files','All 12 files'])
    a=read('annotation_tolerance.tsv')
    section('Dependence on annotation tolerance','An M21 transcript must share the local splice route and the upstream boundary of the terminal exon. This sensitivity varies only how closely that transcript ends to the nominated position.',a,['Radius (nt)','Observed cells','Absent cells','Affected configurations','Read assignments'])
    v=read('G3bp2_stratified_sensitivity.tsv')
    section('Influence of individual ENCODE experiments','Each omission removes both files in the indicated experiment. The odds ratio compares distal with proximal inclusion. The interval conditions on the alignments and uses file strata.',v,['Subset','Files','Experiments','Reads','Pooled OR','Stratified OR','Lower','Upper'])
    r=read('G3bp2_refseq_ends.tsv')
    section('Independent RefSeq crosswalk','Current mouse RefSeq cDNA sequences were checked for the exact splice boundary, focal route and terminal projection. Each row represents an accession.',r,['RefSeq','Route','Shared boundary','mm10 end','End class','A trim'])
    g=read('visual_cortex_molecules.tsv')
    z=g[(g.radius==50)&g.PAS_required.eq(1)&(g.configuration<17)]
    section('Visual-cortex molecule assignments','Distinct unambiguous molecular assignments per library at the primary 50-nt polyadenylation-site filter. The electronic file also includes the wider window and relaxed site filter.',z,[s.replace('_',' ') for s in z.columns])
def liver():
    if (source/'GSE87795_replicate_junctions.tsv').exists():
        donors=read('GSE87795_replicate_junctions.tsv')
        cells=read('GSE87795_liver_cell_coverage.tsv')
        for cutoff in (3,2):
            eligible=cells[cells.positive_markers>=cutoff].groupby(['stage','replicate']).size().rename('cells')
            d=donors[(donors.required_markers==cutoff)&(donors.anchor_nt==15)].merge(eligible,on=['stage','replicate'],validate='many_to_one')
            section(f'Independent E18.5 and P2.5 preparations with at least {cutoff} hepatic markers','Marker expression uses Alb, Ttr and Hnf4a at ≥1 FPKM. Each row for a gene pools only cells from the same deposited biological replicate. L and R are inclusion junctions and S is the shared bypass. Counts use the exact 15-nt quality-filtered anchors. Counts at 12 nt are deposited separately.',d[['gene','stage','replicate','cells','L','R','S','left_depth','right_depth']],['Gene','Age','Rep.','Cells','L','R','S','Left total','Right total'])
    x=read('independent_birth_leads_encode_validation.tsv');z=x.copy()
    section('All nominated whole-liver candidates in the replication cohort','Each nomination was evaluated at two embryonic time points relative to the same P0 group. The discovery and replication percentages are later minus earlier. Dashes indicate missing coverage.',z[['gene','first','all_left_delta','all_right_delta','left_delta','right_delta','junction_min_depth','junction_supported']].replace({np.nan:None}),['Gene','Earlier ENCODE stage','Discovery left','Discovery right','ENCODE left','ENCODE right','Min depth','Supported'])
    x=read('paired_junction_and_transcript_usage.tsv')
    section('Per-specimen model assignments in ENCODE liver','Assigned is the percentage of total gene TPM classified into an exact route. Model inclusion is a percentage of assigned TPM. Leading share uses all gene TPM as its denominator.',x[['gene','biosample','stage','assigned_TPM_pct','model_inclusion_pct','leading_model','leading_route','leading_share']],['Gene','Specimen','Age','Assigned (%)','Model incl. (%)','Leading transcript','Route','Leader (%)'])
    changes=read('transcript_assignment_changes.tsv')
    section('Assignment sensitivity for each E18 and P0 specimen pair','Limits are changes in percentage points at the fitted transcript abundances. Free assignments may differ across specimens. Fixed assignments keep the same route for each transcript identifier.',changes[['gene','E18','P0','lower_change_pp','upper_change_pp','shared_lower_change_pp','shared_upper_change_pp']],['Gene','E18 specimen','P0 specimen','Free min','Free max','Fixed min','Fixed max'])
    post=read('postnatal_trajectory_means.tsv');post=post[post.gene.isin(['Pstk','Sidt2','Tmub2'])]
    section('Whole-liver follow-up across 12 ages','Three independently deposited libraries per age. Percentages are means of specimen fractions, with ranges reported separately at each anchor. The same day −2 and birth libraries were used in nomination.',post[['gene','day','minimum_depth','left','left_min','left_max','right','right_min','right_max']],['Gene','Day','Min depth','Left (%)','Left min','Left max','Right (%)','Right min','Right max'])
    lr=read('liver_long_read_counts.tsv')
    section('Long-read route calls and partial inclusion observations','L only and R only indicate one detected inclusion boundary, in either strand orientation. They are excluded from the complete-inclusion counts in the article. The electronic molecule table retains the read identifier and length.',lr,['File','Stage','Gene','Route','Reads'])
    d=read('prenatal_sorted_junctions.tsv')
    for g in ['Pstk','Sidt2','Tmub2']:
        section(g+' in the DLK-positive prenatal cohort','Left and right inclusion junctions are expressed relative to their respective all-partner denominators. Each row is a separately deposited library.',d[['external_id','age',g+'L',g+'A',g+'R',g+'B']],['Library','Age','Left inclusion','Left total','Right inclusion','Right total'])
    validation()
def validation():
    if not (source/'independent_validation_counts.tsv').exists():return
    d=read('independent_validation_counts.tsv')
    cardiac=d.gene.eq('Mfn2').any()
    routes=['L','R']+(['R66'] if cardiac else [])+['S']
    legend=' L and R are inclusion junctions. S is direct bypass.'
    if cardiac:
        legend+=' At Mfn2, L is shared, R identifies the 83-nt form and R66 identifies the 66-nt form.'
    for k in [15,12]:
        z=d[d.anchor==k]
        section(f'Independent fragment counts with {k}-nt anchors','One vote per fragment per junction, both orientations, with every matched base at Phred 20 or higher.'+legend+' One fragment can support both L and R.',z[['gene','group','run',*routes,'left','right']],['Gene','Group','Run',*routes,'Left (%)','Right (%)'])
    z=read('independent_validation_effects.tsv')
    section('Depth, sample separation and exact randomization','The minimum depth is the smallest of 12 specimen–anchor denominators at a locus. Gaps are oriented in the discovery direction. Each nominal two-sided probability uses all 20 label allocations and the smaller concordant change across both boundaries.',z[['gene','anchor','delta_L','delta_R','signed_gap_L','signed_gap_R','minimum_depth','exact_P','BH_q']],['Gene','Anchor nt','Left Δ','Right Δ','Left gap','Right gap','Depth','P','BH q'])
    z=read('validation_omissions.tsv');z=z[z.anchor==15]
    section('Omitting one specimen per arm','Nine two-versus-two contrasts at each locus quantify influence without treating fragments as independent specimens.',z[['gene','omit_first','omit_second','delta_L','delta_R']],['Gene','Omitted first group','Omitted second group','Left Δ (pp)','Right Δ (pp)'])
if __name__=='__main__':
    jobs={'Conserved_brain_cassettes':conservation,'Cardiac_TET_splicing':cardiac,'Terminal_exon_DTU':terminal,'Perinatal_liver_splicing':liver}
    for name in sys.argv[1:] or jobs:
        path=B/name;source=path/'source_data';title=(path/'manuscript.md').read_text(encoding='utf8').splitlines()[0][2:]
        out=['# Supplementary evidence tables',title];jobs[name]();(path/'supplementary_tables.md').write_text('\n\n'.join(out)+'\n',encoding='utf8')
