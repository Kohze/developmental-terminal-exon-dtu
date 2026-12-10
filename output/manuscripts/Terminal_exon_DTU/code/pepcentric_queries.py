"""Replay the archived PepCentric search IDs, or submit the same enzymatic peptide panel."""
from argparse import ArgumentParser
import json
from pathlib import Path
import re
import time

import pandas as pd
import requests

SRC = Path(__file__).resolve().parents[1] / "source_data"
API = "https://peptidecentric.org/api/"


def get(endpoint, **params):
    response = requests.get(API+endpoint,params=params,timeout=60)
    response.raise_for_status()
    return response.json()


def main(folder, submit):
    folder.mkdir(exist_ok=True,parents=True)
    for row in pd.read_table(SRC/"human_peptide_searches.tsv").itertuples():
        job = row.job
        prefix = folder/("pep_"+row.role)
        if submit:
            reply = get("submit",jobType="peptide",query=row.peptide,enzyme="enzymatic")
            job = re.search(r"UUID = ([a-z0-9-]+)",reply["status"])[1]
            Path(str(prefix)+"_submit.json").write_text(json.dumps(reply,indent=2))
            for _ in range(120):
                if str(get("jobstatus",jobID=job).get("job_complete")) == "1":
                    break
                time.sleep(2)
            else:
                raise RuntimeError(f"Job {job} has not completed.")
        for label, filters in [("raw",{}),("filtered",dict(q=.01,p=.01,e=.01))]:
            reply = get("showSequence",jobID=job,proteinID=0,**filters)
            assert reply["status"] == "request ok"
            Path(str(prefix)+"_"+label+".json").write_text(json.dumps(reply,indent=2))


if __name__ == "__main__":
    cli = ArgumentParser()
    cli.add_argument("folder",type=Path)
    cli.add_argument("--resubmit",action="store_true",help="Submit fresh searches against the current index.")
    args = cli.parse_args()
    main(args.folder,args.resubmit)
