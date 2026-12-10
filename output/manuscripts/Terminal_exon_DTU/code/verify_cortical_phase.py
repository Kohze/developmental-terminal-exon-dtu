"""Verify cortical two-exon counts against the published AllInfo archives or focal extracts."""
import argparse
from collections import defaultdict, Counter
from contextlib import contextmanager
import gzip
import hashlib
import tarfile
from pathlib import Path
import pandas as pd
from cortical_capture import DATA,EDGES,BYPASS,proximal_route

OTHER={b'chr5_92055054_92055383_-',b'chr5_92055503_92056268_-'}
DIRECT=b'chr5_92055054_92056268_-'
@contextmanager
def records(folder,meta,extracts):
    if extracts:
        path=folder/(meta.library+'_VIS_AllInfo.tsv.G3bp2.tsv.gz')
        with gzip.open(path,'rb') as f:yield f
    else:
        path=folder/meta.url.split('/')[-1]
        with path.open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==meta.sha256
        with tarfile.open(path) as tar:
            member,=[x for x in tar if x.isfile()]
            with gzip.GzipFile(fileobj=tar.extractfile(member)) as f:yield f

def main(folder,extracts):
    deposited=pd.read_table(DATA/'phased_tags.tsv.gz',keep_default_na=False)
    observed=Counter()
    for lib in pd.read_table(DATA/'cortex_archives.tsv').itertuples():
        tags=defaultdict(set);n=0
        with records(folder,lib,extracts) as f:
            for line in f:
                v=line.rstrip().split(b'\t')
                if not v[1].startswith(b'ENSMUSG00000029405'):continue
                n+=1;chain=set(v[5].split(b';%;'))
                if EDGES<=chain and BYPASS not in chain:route='include'
                elif EDGES.isdisjoint(chain) and BYPASS in chain:route='skip'
                else:continue
                inc=OTHER<=chain;skip=DIRECT in chain
                other=('include' if inc else 'skip') if inc!=skip else ''
                tags[v[3],v[4]].add((v[2],route,other,proximal_route(v) is not None))
        assert n==lib.assigned_g3bp2
        for records_for_tag in tags.values():
            if len({r[:2] for r in records_for_tag})!=1:continue
            for scope in ['route resolved','fixed proximal end']:
                routes={r[2] for r in records_for_tag if r[2] and (scope=='route resolved' or r[3])}
                if len(routes)==1:
                    observed[lib.library,scope,next(iter(records_for_tag))[1],routes.pop()]+=1
    wanted=deposited[deposited.window.isin(['route resolved','fixed proximal end'])&deposited.adjacent.ne('')]
    assert dict(observed)==wanted.groupby(['library','window','cassette','adjacent']).size().to_dict()
    print('Verified both phase definitions in all eight libraries.')
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('folder',type=Path);p.add_argument('--extracts',action='store_true')
    args=p.parse_args();main(args.folder,args.extracts)
