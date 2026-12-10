"""Verify original recount3 brain files and reproduce the compact locus matrices."""
from argparse import ArgumentParser
import csv
import gzip
import hashlib
from pathlib import Path
import pandas as pd

from human_junction_and_peptide import COORD, SRC


def main(folder):
    manifest = pd.read_table(SRC/"gtex_recount3_sources.tsv")
    paths = {}
    for r in manifest.itertuples():
        name = r.url.rsplit("/",1)[1]
        path = folder/name
        with path.open("rb") as f:
            assert hashlib.file_digest(f,"sha256").hexdigest() == r.sha256
        paths[name.split(".")[-2]] = path
    coords = list(COORD.values()) + [(75648742,75653982),(75654082,75655065)]
    with gzip.open(paths["RR"],"rt") as s:
        rows = csv.DictReader(s,delimiter="\t")
        local = [dict(row=i,**r) for i,r in enumerate(rows,1)
                 if r["chromosome"]=="chr4" and r["strand"]=="-"
                 and any(abs(int(r["start"])-a)<=12 and abs(int(r["end"])-b)<=12 for a,b in coords)]
    rr = pd.DataFrame(local)
    pd.testing.assert_frame_equal(rr.astype(str),pd.read_table(SRC/"gtex_recount3_rows.tsv",dtype=str))
    selected = set(rr.row)
    last_target = max(selected)
    records = []
    with gzip.open(paths["MM"],"rb") as matrix:
        assert matrix.readline().startswith(b"%%MatrixMarket matrix coordinate integer general")
        line = matrix.readline()
        while line.startswith(b"%"):
            line = matrix.readline()
        nrow,ncol,nnz = map(int,line.split())
        for line in matrix:
            idx = int(line.partition(b"\t")[0])
            if idx > last_target:
                break
            if idx in selected:
                records.append(list(map(int,line.split())))
    stored = pd.read_table(SRC/"gtex_recount3_junctions.tsv.gz")
    pd.testing.assert_frame_equal(pd.DataFrame(records,columns=stored.columns),stored)
    ids = pd.read_table(paths["ID"])
    metadata = pd.read_table(paths["MD"],low_memory=False)
    cols = pd.read_table(SRC/"gtex_recount3_columns.tsv.gz")
    rebuilt = ids.merge(metadata[cols.columns.drop("column")],on="rail_id",validate="one_to_one",sort=False)
    assert len(rebuilt) == ncol and rebuilt.rail_id.tolist()==ids.rail_id.tolist()
    pd.testing.assert_frame_equal(rebuilt,cols.drop(columns="column"))
    print(f"Verified {nrow:,} by {ncol:,} matrix with {nnz:,} entries and {len(stored):,} archived locus entries.")


if __name__ == "__main__":
    cli = ArgumentParser()
    cli.add_argument("folder",type=Path,help="Directory with the four files under their public basename.")
    main(cli.parse_args().folder)

