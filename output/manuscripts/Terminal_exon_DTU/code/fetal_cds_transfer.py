"""Find complete G3bp2 CDSs and exact junction signatures in E14.5 cortical PacBio records."""
from argparse import ArgumentParser
import gzip
import hashlib
import re
import pandas as pd

from two_exon_reads import EDGES, ROOT, SRC, coding_words


def reverse(seq):
    return seq.translate(bytes.maketrans(b"ACGT",b"TGCA"))[::-1]


def probes():
    genome=ROOT/"analysis/tissue_switches/heart_reference/genome.fa"
    _,offset,width,stride=pd.read_table(str(genome)+".fai",header=None,index_col=0).loc["chr5"]
    def pos(k):return offset+k//width*stride+k%width
    with genome.open("rb") as f:
        def part(a,b):
            f.seek(pos(a))
            return b"".join(f.read(pos(b-1)-pos(a)+1).split()).upper()
        return [part(a-15,a)+part(b,b+15) for a,b in EDGES]


def classify(hits):
    a,b,skip=hits
    if a>=0 and b>a and skip<0:return "retained"
    if a<0 and b<0 and skip>=0:return "skipped"
    return "unresolved"


def main(folder):
    meta=folder.parent/"e145_cortex_pacbio_manifest.tsv"
    if meta.exists():
        manifest=pd.read_table(meta)
    else:
        manifest=pd.read_table(SRC/"fetal_cds_inputs.tsv").rename(columns={"biosample":"sample","records":"spots","bytes":"size"})
        manifest["filename"]=manifest.run+"_subreads.fastq.gz"
    words=probes()
    cds=coding_words()
    gate=re.compile(b"|".join(words+[reverse(w) for w in words]))
    matches=[];qc=[]
    for r in manifest.itertuples():
        path=folder/r.filename
        with path.open("rb") as f:sha=hashlib.file_digest(f,"sha256").hexdigest()
        expected=r.sha256 if hasattr(r,"sha256") else path.with_suffix(".sha256").read_text().strip()
        assert sha==expected and path.stat().st_size==r.size
        n=0
        with gzip.open(path,"rb") as f:
            while header:=f.readline():
                seq=f.readline().strip().upper();separator=f.readline();quality=f.readline().strip()
                assert header.startswith(b"@") and separator.startswith(b"+") and len(quality)==len(seq)
                n+=1
                if not gate.search(seq):continue
                hits=[]
                for strand,s in [("+",seq),("-",reverse(seq))]:
                    pos=[s.find(word) for word in words]
                    route99,route119=classify(pos[:3]),classify(pos[3:])
                    if max(pos)<0:continue
                    # The 119-nt cassette is first in increasing genomic order.
                    phased=(route99!="unresolved" and route119!="unresolved" and
                            max(pos[3:]) < min(x for x in pos[:3] if x>=0))
                    found=[len(w)//3-1 for w in cds.values() if w in s]
                    assert len(found)<=1
                    hits.append((strand,route99,route119,phased,found[0] if found else 0))
                assert len(hits)==1
                matches.append([r.run,r.population,header.split()[0][1:].decode(),len(seq),*hits[0]])
        assert n==r.spots
        qc.append([r.run,r.population,r.gsm,r.sample,n,r.size,sha,r.url])
    df=pd.DataFrame(matches,columns="run population record length orientation exon99 exon119 phased exact_cds_aa".split())
    assert df.record.is_unique
    df.to_csv(SRC/"fetal_cds_records.tsv",sep="\t",index=False)
    pd.DataFrame(qc,columns="run population gsm biosample records bytes sha256 url".split()).to_csv(SRC/"fetal_cds_inputs.tsv",sep="\t",index=False)
    print(df.groupby(["population","exon99","exon119","phased","exact_cds_aa"]).size().to_string())


if __name__=="__main__":
    from pathlib import Path
    p=ArgumentParser();p.add_argument("folder",type=Path);main(p.parse_args().folder)
