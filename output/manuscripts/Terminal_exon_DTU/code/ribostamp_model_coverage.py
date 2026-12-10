"""Audit reportability of the seven GENCODE M39 bypass models in P25 hippocampus."""
from argparse import ArgumentParser
import gzip
import hashlib
from pathlib import Path
import pandas as pd
from two_exon_reads import SRC

if __name__=="__main__":
    cli=ArgumentParser();cli.add_argument("folder",type=Path);folder=cli.parse_args().folder
    annotation=pd.read_table(SRC/"mm39_annotation.tsv")
    models=annotation.loc[annotation.model.str.startswith("ENSMUST"),["model","bypass"]].copy()
    models["model"]=models.model.str.split(".").str[0]
    wanted=set(models.model)
    rows=[];provenance=[]
    for path in sorted(folder.glob("*_transcript_id.tsv.gz")):
        sample=path.name.split("_")[0];metric="edits" if "number_edits" in path.name else "reads"
        with path.open("rb") as src:sha=hashlib.file_digest(src,"sha256").hexdigest()
        provenance.append([sample,metric,path.stat().st_size,sha,
            f"https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM9380nnn/{sample}/suppl/{path.name}"])
        found={}
        with gzip.open(path,"rt") as f:
            next(f)
            for line in f:
                tid,rest=line.split("\t",1)
                if tid in wanted:found[tid]=sum(map(float,rest.split()))
        for m in models.itertuples():rows.append([sample,metric,m.model,m.bypass,m.model in found,found.get(m.model)])
    assert len(provenance)==6
    pd.DataFrame(provenance,columns="sample metric bytes sha256 url".split()).to_csv(SRC/"ribostamp_inputs.tsv",sep="\t",index=False)
    pd.DataFrame(rows,columns="sample metric model bypass present value".split()).to_csv(SRC/"ribostamp_model_coverage.tsv",sep="\t",index=False)
