"""Import verified study-specific source extracts. See README for the archive layout."""
from argparse import ArgumentParser
import csv
import gzip
import hashlib
import json
from pathlib import Path
import re
import shutil
import zipfile

import pandas as pd
from two_exon_reads import SRC, flank_words
from third_splice_choice import models

WILD = "https://wwwuser.gwdguser.de/~evolbio/evolgen/wildmouse/mouse_population_isoform/Alignment_Bam/Iso-Seq/Main_Exp/"


def digest(path, algorithm="sha256"):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream,algorithm).hexdigest()


def mouse_inputs(folder):
    native = pd.read_table(folder/"native_inputs.tsv")
    assert len(native) == 4 and native.run_accession.is_unique
    files = []
    for r in native.itertuples():
        fastq = folder/(r.run_accession+".fq.gz")
        assert fastq.stat().st_size == r.fastq_bytes and digest(fastq,"md5") == r.fastq_md5
        log = (folder/(r.run_accession+".native.log")).read_text()
        assert sum(map(int,re.findall(r"mapped (\d+) sequences",log))) == r.read_count
        path = folder/(r.run_accession+".native.sam")
        files.append([r.run_accession,"native",path.name,"https://"+r.fastq_ftp,"GRCm38","chr5:92050001-92090000",digest(path)])
    shutil.copyfile(folder/"native_inputs.tsv",SRC/"native_rna_inputs.tsv")
    wild = [f"{group}{i}" for group,n in (("FR",8),("GE",8),("IR",8),("KA",8),("TA",8),("SL",4),("SP",4)) for i in range(1,n+1)]
    for s in wild:
        path = folder/("wild_"+s+".sam")
        bam_url = WILD+s+"_mapped_sorted.bam"
        assert bam_url in path.read_text() and "5:92200001-92232000" in path.read_text()
        files.append([s,"consensus",path.name,bam_url,"GRCm39","5:92200001-92232000",digest(path)])
    cols = ["sample","method","member","source","assembly","alignment_region_1based","sam_sha256"]
    pd.DataFrame(files,columns=cols).to_csv(SRC/"independent_mouse_alignments.tsv",sep="\t",index=False)
    with zipfile.ZipFile(SRC/"independent_mouse_locus_sam.zip","w",zipfile.ZIP_DEFLATED) as archive:
        for _,_,name,*_ in files:
            archive.write(folder/name,name)
    cds,acceptors = models()
    events = ["99_left","99_right","99_skip","119_left","119_right","119_skip","reference","alternative"]
    signatures = list(flank_words().values()) + [w[7:23].decode() for w in acceptors]
    pd.DataFrame(zip(events,signatures),columns=["event","genomic_forward_8plus8"]).to_csv(SRC/"mouse_junction_signatures.tsv",sep="\t",index=False)
    rows = [[*key,len(seq)//3-1,seq.decode()] for key,seq in cds.items()]
    pd.DataFrame(rows,columns=["exon99","exon119","acceptor","aa","genomic_forward_cds"]).to_csv(SRC/"mouse_complete_cds_signatures.tsv",sep="\t",index=False)


def human_inputs(folder):
    metadata = json.loads((folder/"gtex_manifest.json").read_text())
    for item in metadata:
        assert digest(folder/item["file"]) == item["sha256"]
    matrix = json.loads((folder/"gtex_matrix_source.json").read_text())
    matrix["file"] = "gtex.junctions.BRAIN.UNIQUE.MM.gz"
    pd.DataFrame([*metadata,matrix]).to_csv(SRC/"gtex_recount3_sources.tsv",sep="\t",index=False)
    ids = pd.read_table(folder/"gtex.unique.ID.gz")
    info = pd.read_table(folder/"gtex.brain.MD.gz",low_memory=False)
    fields = ["rail_id","run_acc","external_id","SAMPID","SUBJID","SMTSD"]
    s = ids.merge(info[fields],on="rail_id",validate="one_to_one",sort=False)
    assert len(s) == matrix["columns"] and s.rail_id.tolist() == ids.rail_id.tolist() and not s[["rail_id","external_id","SAMPID","SUBJID","SMTSD"]].isna().any().any()
    s.insert(0,"column",range(1,len(s)+1))
    s.to_csv(SRC/"gtex_recount3_columns.tsv.gz",sep="\t",index=False)
    shutil.copyfile(folder/"gtex_region_rows.tsv",SRC/"gtex_recount3_rows.tsv")
    entries = pd.read_table(folder/"gtex_region_matrix.tsv")
    assert len(entries) == matrix["selected_entries"] and entries.row.nunique() == matrix["selected_rows"]
    entries.to_csv(SRC/"gtex_recount3_junctions.tsv.gz",sep="\t",index=False)


def proteins(folder):
    src = pd.read_table(folder/"proteomics_summary.tsv")
    with zipfile.ZipFile(SRC/"pepcentric_responses.zip","w",zipfile.ZIP_DEFLATED) as archive:
        for r in src.itertuples():
            for kind in ("submit","raw","filtered"):
                p = folder/f"pep_{r.role}_{kind}.json"
                archive.write(p,p.name)
        for name in ("pepcentric_stats.json","pep_junction_nominal_psms.tsv","retained_brain_spectra.tsv"):
            archive.write(folder/name,name)
    fasta = folder/"gencode.v50.pc_translations.fa.gz"
    assert digest(fasta,"md5") == "509a89a4c3bb8c594baac50d4d57e589"
    matches = []
    total = 0
    with gzip.open(fasta,"rt") as f:
        header = None
        sequence = []
        for line in f:
            if line.startswith(">"):
                if header and "EFFMTDYVSR" in "".join(sequence):
                    matches.append(header)
                total += 1
                header,sequence = line[1:].strip().split("|"),[]
            else:
                sequence.append(line.strip())
        if header and "EFFMTDYVSR" in "".join(sequence):
            matches.append(header)
    assert total == 382428 and len(matches) == 5
    rows = [[h[0],h[1],h[2],h[5],h[6],h[7],total] for h in matches]
    pd.DataFrame(rows,columns=["protein","transcript","gene_id","model","gene","aa","translations_searched"]).to_csv(SRC/"gencode50_bypass_peptide.tsv",index=False,sep="\t")


if __name__ == "__main__":
    cli = ArgumentParser()
    cli.add_argument("folder",type=Path)
    folder = cli.parse_args().folder
    mouse_inputs(folder)
    human_inputs(folder)
    proteins(folder)

