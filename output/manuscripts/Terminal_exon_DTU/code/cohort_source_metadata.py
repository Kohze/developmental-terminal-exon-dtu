"""Repeat the official GTEx v8 BA9 catalogue and Zhang et al. specimen lookups."""
from hashlib import sha256
from io import BytesIO
from pathlib import Path
import pandas as pd
import requests

SRC = Path(__file__).resolve().parents[1] / "source_data"


def fetch_mouse():
    url = "https://edmond.mpg.de/api/access/datafile/252309"
    r = requests.get(url,timeout=60)
    r.raise_for_status()
    assert sha256(r.content).hexdigest() == "fbb9a0374124f81463b8d916bfc10077d52eb7136b22221b92a4a1e4614bbf75"
    d = pd.read_excel(BytesIO(r.content),sheet_name="Data S1B",header=2)
    d["sample"] = d["Individual ID"].ffill()
    rows = []
    for sample,g in d.groupby("sample"):
        b = g.iloc[0]
        rows.append([sample,b["Species"],b["Subspecies"],b["Population (Geographic region)"],b["Sex"],b["Age (weeks)"],b["Organ"],
                     b["ENA study accession"],b["ENA sample accession"],",".join(g["ENA run accession"].dropna().astype(str)),url])
    fields = ["sample","species","subspecies","population","sex","age_weeks","organ","study","biosample","raw_runs","source"]
    out = pd.DataFrame(rows,columns=fields)
    targets = pd.read_table(SRC/"independent_mouse_alignments.tsv")
    assert set(out["sample"]) == set(targets.loc[targets.method.eq("consensus"),"sample"]) and out.biosample.is_unique
    out.to_csv(SRC/"mouse_consensus_specimens.tsv",index=False,sep="\t")
    print(out.groupby(["species","sex"]).age_weeks.agg(["min","max","count"]))


def official_gtex():
    url = "https://gtexportal.org/api/v2/expression/medianJunctionExpression"
    params = dict(datasetId="gtex_v8",gencodeId="ENSG00000138757.14",tissueSiteDetailId="Brain_Frontal_Cortex_BA9",itemsPerPage=250)
    r = requests.get(url,params=params,timeout=60)
    r.raise_for_status()
    result = r.json()
    assert result["paging_info"]["numberOfPages"] == 1
    s = pd.DataFrame(result["data"])
    s["url"] = r.url
    s.to_csv(SRC/"gtex_portal_ba9_catalogue.tsv",index=False,sep="\t")
    print(s.loc[s.junctionId.isin(["chr4_75645703_75646337","chr4_75646457_75647028","chr4_75645703_75647028"]),["junctionId","median"]])


if __name__ == "__main__":
    fetch_mouse()
    official_gtex()
