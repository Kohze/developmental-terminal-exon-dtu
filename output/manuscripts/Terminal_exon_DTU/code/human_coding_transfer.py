"""Reconcile RNA count models with exact human exon chains and translated reference models."""
import argparse
from collections import defaultdict
import gzip
import hashlib
import io
from itertools import product
import json
from os.path import commonprefix
from pathlib import Path
import re
import pandas as pd

from two_exon_reads import SRC, coding_words

GENE="ENSG00000138757"
EDGES=[(75648741,75653982,75654081,75655065),(75645702,75646337,75646456,75647028)]
MODELS=["ENST00000359707","ENST00000357854","ENST00000677060","ENST00000677952","ENST00001036163"]


def choices(exons):
    es=sorted(exons)
    edges={(a[1],b[0]) for a,b in zip(es,es[1:])}
    out=[]
    for a,b,c,d in EDGES:
        inside={(a,b),(c,d)}<=edges
        bypass=(a,d) in edges
        assert not (inside and bypass)
        out.append("retained" if inside else "skipped" if bypass else "unresolved")
    return tuple(out)


def samples(folder):
    gtf=folder/"extended_annotations.gtf.gz"
    exons=defaultdict(list)
    with gzip.open(gtf,"rt") as f:
        for line in f:
            if '"'+GENE+'"' not in line:continue
            a=line.split("\t")
            if a[2]=="exon":
                assert a[0] in ["4","chr4"] and a[6]=="-"
                exons[re.search(r'transcript_id "([^"]+)',a[8])[1]].append((int(a[3])-1,int(a[4])))
    annotation=pd.DataFrame([[tx,*choices(es),",".join(f"{a}-{b}" for a,b in sorted(es))] for tx,es in exons.items()],
                            columns=["transcript_id","exon99","exon119","exons_GRCh38_BED"])
    annotation.to_csv(SRC/"human_cortex_catalogue.tsv",sep="\t",index=False)
    meta=pd.read_table(folder/"metadata.tsv",usecols=["sample_and_flowcell_id","ebbert_ad_status"])
    meta=meta.rename(columns={"sample_and_flowcell_id":"sample","ebbert_ad_status":"group"})
    assert meta["sample"].is_unique
    counts=[]
    for label in ["fullLength","unique"]:
        with gzip.open(folder/(label+"_transcript_expression_counts.tsv.gz"),"rt") as f:
            text=next(f)+"".join(line for line in f if line.split("\t",2)[1]==GENE)
        d=pd.read_table(io.StringIO(text)).drop(columns="gene_id").melt(id_vars="transcript_id",var_name="sample",value_name="count")
        assert set(d.transcript_id)==set(annotation.transcript_id) and set(d["sample"])==set(meta["sample"])
        counts.append(d.assign(metric=label).merge(meta,on="sample",validate="many_to_one"))
    counts=pd.concat(counts).merge(annotation.drop(columns="exons_GRCh38_BED"),on="transcript_id",validate="many_to_one")
    counts.to_csv(SRC/"human_cortex_transcript_counts.tsv.gz",sep="\t",index=False)
    grouped=counts.groupby(["metric","group","sample","exon99","exon119"],as_index=False)["count"].sum()
    report=grouped.groupby(["metric","group","exon99","exon119"])["count"].agg(total="sum",samples="size",detected=lambda x:(x>0).sum())
    report.to_csv(SRC/"human_cortex_route_support.tsv",sep="\t")
    print(report.loc[(slice(None),slice(None),"retained","skipped"),:].to_string())


def references(ensembl,uniprot):
    code=dict(zip(map("".join,product("TCAG",repeat=3)),"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"))
    mouse={}
    for key,word in coding_words().items():
        s=word.decode().translate(str.maketrans("ACGT","TGCA"))[::-1]
        protein="".join(code[s[i:i+3]] for i in range(0,len(s),3))
        assert protein.endswith("*") and "*" not in protein[:-1]
        mouse[key]=protein[:-1]
    snapshot=SRC/"ortholog_reference_records.json"
    if ensembl:
        entry=json.loads(uniprot.read_text(encoding="utf8"))
        raw=json.loads((ensembl/"homo_sapiens.json").read_text())
        refs={t["id"]:{"version":t["version"],"strand":t["strand"],"length":t["Translation"]["length"],
                       "exons":[[e["start"]-1,e["end"]] for e in t["Exon"]],
                       "seq":json.loads((ensembl/(t["id"]+".json")).read_text())["seq"]} for t in raw["Transcript"] if t["id"] in MODELS}
        entry={k:entry[k] for k in ["primaryAccession","entryAudit","sequence","features"]}
        entry["features"]=[f for f in entry["features"] if f.get("description") in ["NTF2","RRM","RG-rich region"]]
        snapshot.write_text(json.dumps({"assembly":raw["assembly_name"],"ensembl_gene":raw["id"],"models":refs,"uniprot":entry},indent=2),encoding="utf8")
    saved=json.loads(snapshot.read_text(encoding="utf8"));entry=saved["uniprot"]
    canonical=mouse["retained","retained"]
    assert entry["primaryAccession"]=="P97379" and canonical==entry["sequence"]["value"]
    regions=[[f["description"],f["location"]["start"]["value"],f["location"]["end"]["value"]] for f in entry["features"]
             if f.get("description") in ["NTF2","RRM","RG-rich region"]]
    pd.DataFrame(regions,columns=["feature","start","end"]).assign(accession="P97379",version=entry["entryAudit"]["entryVersion"]).to_csv(
        SRC/"g3bp2_domains.tsv",sep="\t",index=False)
    models=saved["models"]
    sequences=[["mouse","M21 reconstructed",*k,p] for k,p in mouse.items()]
    for tx in MODELS:
        v=models[tx]
        seq=v["seq"]
        assert v["length"]==len(seq) and v["strand"]==-1
        states=choices(v["exons"])
        assert "unresolved" not in states
        sequences.append(["human",tx+"."+str(v["version"]),*states,seq])
    out=[]
    for species,tx,first,second,seq in sequences:
        reference=next(s[-1] for s in sequences if s[0]==species and s[2:4]==[first,"retained"])
        prefix=len(commonprefix([reference,seq]))
        out.append([species,tx,first,second,len(seq),prefix,seq[prefix:],hashlib.sha256(seq.encode()).hexdigest()])
    pd.DataFrame(out,columns=["species","model","exon99","exon119","aa","canonical_prefix","replacement_tail","protein_sha256"]).to_csv(
        SRC/"ortholog_coding_consequences.tsv",sep="\t",index=False)


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--counts",type=Path);cli.add_argument("--ensembl",type=Path);cli.add_argument("--uniprot",type=Path)
    args=cli.parse_args()
    if args.counts:samples(args.counts)
    references(args.ensembl,args.uniprot)
