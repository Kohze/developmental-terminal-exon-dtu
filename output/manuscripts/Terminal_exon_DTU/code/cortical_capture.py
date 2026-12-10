"""Recount annotated barcodes and separate sampling, molecular recovery and splice choice."""
import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import gzip
import hashlib
from itertools import permutations, product
from pathlib import Path
import tarfile

import numpy as np
import pandas as pd

FOLDER = Path(__file__).resolve().parents[1]
DATA = FOLDER / 'source_data'
EDGES = {b'chr5_92058071_92063336_-', b'chr5_92063436_92064324_-'}
BYPASS = b'chr5_92058071_92064324_-'


def proximal_route(fields):
    introns = set(fields[5].split(b';%;'))
    if BYPASS in introns and introns.isdisjoint(EDGES):
        route = 'skip'
    elif BYPASS not in introns and EDGES <= introns:
        route = 'include'
    else:
        return None
    blocks = [v.rsplit(b'_', 3) for v in fields[8].strip().split(b';%;') if v]
    if not blocks:
        return None
    chrom, start, stop, strand = min(blocks, key=lambda x: int(x[1]))
    pos = int(start) - 1
    if (chrom, stop, strand) != (b'chr5', b'92055053', b'-') or abs(pos-92054499)>50:
        return None
    site = fields[7].rsplit(b'_',3)
    if len(site)==4 and (site[0],site[3])==(chrom,strand) and int(site[1])-51<=pos<=int(site[2])+50:
        return route


def scan(job):
    path, lib, digest, expected, assigned = job
    with path.open('rb') as f:
        assert hashlib.file_digest(f,'sha256').hexdigest()==digest, path
    population = defaultdict(set)
    class_reads = Counter()
    qualified = defaultdict(set)
    gene_reads = total = 0
    with tarfile.open(path) as tar:
        member, = [m for m in tar if m.isfile()]
        with gzip.GzipFile(fileobj=tar.extractfile(member)) as f:
            for line in f:
                total += 1
                _, gene, label, barcode, _ = line.split(b'\t',4)
                population[label].add(barcode)
                class_reads[label] += 1
                if gene.split(b'.',1)[0] == b'ENSMUSG00000029405':
                    gene_reads += 1
                    fields = line.split(b'\t')
                    route = proximal_route(fields)
                    if route:
                        qualified[(barcode,fields[4])].add((label,route))
    assert total==expected and gene_reads==assigned
    seen = set()
    broad = defaultdict(set)
    depth = Counter()
    for label, barcodes in population.items():
        age, mouse, region, cls, _, _ = label.decode().split('::')
        assert region=='VisCortex' and age+'_SC_'+mouse==lib
        assert seen.isdisjoint(barcodes), (lib,label)
        seen.update(barcodes)
        broad[cls].update(barcodes)
        depth[cls] += class_reads[label]
    molecules = []
    for (barcode,umi), assignments in qualified.items():
        if len(assignments)==1:
            label, route = next(iter(assignments))
            molecules.append([lib, barcode.decode(),umi.decode(),*label.decode().split('::')[3:],route])
    return [[lib,k,len(v),depth[k]] for k,v in broad.items()], molecules


def rebuild(cache):
    manifest=pd.read_table(DATA/'cortex_archives.tsv')
    jobs=[(cache/r.url.split('/')[-1],r.library,r.sha256,r.records,r.assigned_g3bp2) for r in manifest.itertuples()]
    with ProcessPoolExecutor(4) as pool:
        results=list(pool.map(scan,jobs))
    pd.DataFrame([r for counts,_ in results for r in counts],columns=['library','class','barcodes','allinfo_reads']).sort_values(
        ['library','class']).to_csv(DATA/'cortex_library_barcodes.tsv',sep='\t',index=False)
    ids=pd.DataFrame([r for _,molecules in results for r in molecules],columns='library barcode umi broad_class cell_class subtype route'.split())
    ids.sort_values(['library','barcode','umi']).to_csv(DATA/'cortex_proximal_tags.tsv.gz',sep='\t',index=False)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--archives',type=Path,help='directory containing the eight AllInfo tar archives')
    args=parser.parse_args()
    if args.archives:
        rebuild(args.archives)
    ids=pd.read_table(DATA/'cortex_proximal_tags.tsv.gz')
    assert not ids.duplicated(['library','barcode','umi']).any()
    published=pd.read_table(DATA/'visual_cortex_molecules.tsv').query("gene=='G3bp2' and PAS_required==1 and radius==50").copy()
    published['library']=published.age+'_SC_'+published.specimen
    expected=published.groupby(['library','route']).molecules.sum()
    pd.testing.assert_series_equal(ids.groupby(['library','route']).size(),expected,check_names=False)
    cells=ids.groupby(['library','broad_class','barcode','route']).size().unstack(fill_value=0)
    cells['cell_pct']=100*cells.include/(cells.include+cells.skip)
    cells['mixed']=(cells.include>0)&(cells.skip>0)
    by_cell=cells.groupby(level=['library','broad_class']).agg(equal_cell_pct=('cell_pct','mean'),mixed_barcodes=('mixed','sum'))
    by_cell.to_csv(DATA/'cortex_equal_cell.tsv',sep='\t')
    barcodes=pd.read_table(DATA/'cortex_library_barcodes.tsv').set_index(['library','class'])
    sizes=ids.groupby(['library','broad_class']).size()
    counts=ids.groupby(['library','broad_class','route']).size().unstack(fill_value=0)
    counts.index.names=barcodes.index.names
    z=counts.join(barcodes,how='outer',validate='one_to_one')
    assert not z.isna().any().any()
    z['yield_per_barcode']=(z.include+z.skip)/z.barcodes
    z['inclusion_pct']=100*z.include/(z.include+z.skip)
    z['barcode_share']=z.barcodes/z.groupby(level=0).barcodes.transform('sum')
    z['reads_per_barcode']=z.allinfo_reads/z.barcodes
    z['tags_per_read']=(z.include+z.skip)/z.allinfo_reads
    z.to_csv(DATA/'cortex_class_recovery.tsv',sep='\t')
    def psi(parameters):
        weights=np.prod(parameters[:-1],axis=0)
        return weights.dot(parameters[-1])/weights.sum()
    def contributions(early,late,cols):
        init=z.loc[early,cols].sort_index().to_numpy().T
        end=z.loc[late,cols].sort_index().to_numpy().T
        differences=[]
        for order in permutations(range(len(cols))):
            state=init.copy()
            delta=np.zeros(len(cols))
            for i in order:
                before=psi(state)
                state[i]=end[i]
                delta[i]=psi(state)-before
            differences.append(delta)
        components=np.mean(differences,axis=0)
        observed=psi(end)-psi(init)
        assert np.isclose(components.sum(),observed)
        return [early,late,observed,*components]
    results=[]; depth_results=[]
    libs=sizes.index.get_level_values(0).unique()
    for early,late in product([s for s in libs if s.startswith('P14')],[s for s in libs if s.startswith('P56')]):
        results.append(contributions(early,late,['barcode_share','yield_per_barcode','inclusion_pct']))
        depth_results.append(contributions(early,late,['barcode_share','reads_per_barcode','tags_per_read','inclusion_pct']))
    pd.DataFrame(results,columns='early late observed_pp barcode_mix_pp recovery_pp within_class_pp'.split()).to_csv(
        DATA/'cortex_capture_decomposition.tsv',sep='\t',index=False)
    pd.DataFrame(depth_results,columns='early late observed_pp barcode_mix_pp reads_per_barcode_pp tags_per_read_pp within_class_pp'.split()).to_csv(
        DATA/'cortex_capture_depth_sensitivity.tsv',sep='\t',index=False)

if __name__=='__main__':
    main()
