"""Recount GTEx local junctions and independently tabulate the archived spectrum searches."""
import json
from pathlib import Path
import re
import zipfile

import pandas as pd

SRC = Path(__file__).resolve().parents[1] / "source_data"
COORD = {"left119":(75645703,75646337),"right119":(75646457,75647028),
         "skip119":(75645703,75647028),"skip99":(75648742,75655065)}


def donors():
    meta = pd.read_table(SRC/"gtex_recount3_columns.tsv.gz")
    rows = pd.read_table(SRC/"gtex_recount3_rows.tsv")
    matrix = pd.read_table(SRC/"gtex_recount3_junctions.tsv.gz")
    assert not matrix.duplicated(["row","column"]).any()
    assert matrix.column.isin(meta.column).all() and (matrix.unique_reads > 0).all()
    for name,(start,end) in COORD.items():
        row, = rows.loc[rows.chromosome.eq("chr4") & rows.strand.eq("-") & rows.start.eq(start) & rows.end.eq(end),"row"]
        counts = matrix.loc[matrix.row.eq(row)].set_index("column").unique_reads
        meta[name] = meta.column.map(counts).fillna(0).astype(int)
    # Choose the lexicographically first specimen/run before looking at junction depth.
    selected = meta.sort_values(["SAMPID","external_id","rail_id"]).drop_duplicates(["SUBJID","SMTSD"]).copy()
    selected["local_depth"] = selected[["left119","right119"]].min(axis=1) + selected.skip119
    out = []
    for threshold in (0,10,20,40):
        eligible = selected.loc[selected.local_depth.ge(threshold)]
        for region in sorted(selected.SMTSD.unique()):
            s = eligible.loc[eligible.SMTSD.eq(region)]
            out.append([region,threshold,selected.loc[selected.SMTSD.eq(region),"SUBJID"].nunique(),len(s),
                        *(int(s.skip119.ge(n).sum()) for n in (1,2,3,5)),int(s.skip119.sum()),int(s.skip99.ge(2).sum())])
        by_donor = eligible.groupby("SUBJID").skip119.max()
        out.append(["Any eligible region",threshold,selected.SUBJID.nunique(),len(by_donor),
                    *(int(by_donor.ge(n).sum()) for n in (1,2,3,5)),None,None])
    cols = ["region","min_local_depth","donors_total","donors_eligible","bypass_ge1","bypass_ge2","bypass_ge3","bypass_ge5","bypass_reads","exon99_bypass_ge2"]
    report = pd.DataFrame(out,columns=cols)
    report.to_csv(SRC/"gtex_donor_region_summary.tsv",index=False,sep="\t")
    selected.to_csv(SRC/"gtex_selected_donor_regions.tsv.gz",index=False,sep="\t")
    print(report.loc[report.min_local_depth.eq(20)].to_string(index=False))


def spectra():
    summary = []
    with zipfile.ZipFile(SRC/"pepcentric_responses.zip") as archive:
        def response(name):
            return json.loads(archive.read(name))
        for filename in sorted(x for x in archive.namelist() if x.endswith("_raw.json")):
            prefix = filename[:-9]
            raw = response(filename)
            result, = raw["results"]
            filtered = response(prefix+"_filtered.json")["results"]
            accepted = filtered[0] if filtered else {}
            job = re.search(r"UUID = ([a-z0-9-]+)",response(prefix+"_submit.json")["status"])[1]
            summary.append([prefix[4:],result["sequence"],job,raw["candidates"],result["psms"],result["dataset_count"],
                            result["qvalue"],result["pvalue"],result["evalue"],accepted.get("psms",0),
                            accepted.get("dataset_count",0),accepted.get("run_count",0)])
        candidates = pd.read_table(archive.open("pep_junction_nominal_psms.tsv"))
        candidates.sort_values("evalue").to_csv(SRC/"bypass_candidate_spectra.tsv",sep="\t",index=False)
    cols = "role peptide job candidates raw_psms raw_datasets sequence_q sequence_p best_E accepted_psms accepted_datasets accepted_runs".split()
    pd.DataFrame(summary,columns=cols).to_csv(SRC/"human_peptide_searches.tsv",sep="\t",index=False)


if __name__ == "__main__":
    donors()
    spectra()
