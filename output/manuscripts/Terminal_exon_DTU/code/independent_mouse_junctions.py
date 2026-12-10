"""Recount archived whole-brain consensus and native RNA locus records from their SAM CIGARs."""
from pathlib import Path
from itertools import product
import re
import zipfile
import pandas as pd

SRC = Path(__file__).resolve().parents[1] / "source_data"
GENETIC_CODE = dict(zip(map("".join,product("TCAG",repeat=3)),
                        "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"))


def reverse_complement(seq):
    return seq.translate(str.maketrans("ACGT","TGCA"))[::-1]


def translate(seq):
    return "".join(GENETIC_CODE.get(seq[i:i+3],"X") for i in range(0,len(seq)-2,3))
# Genome-order introns, zero-based half-open. GRCm39 boundaries were checked
# against ENSMUST00000164378.8 exons in the GSE246705 extended GTF.
EDGES = {
    "native": [(92058070,92063336),(92063435,92064324),(92058070,92064324),
               (92055053,92055383),(92055502,92056268),(92055053,92056268),
               (92065854,92066491),(92065848,92066491)],
    "consensus": [(92205929,92211195),(92211294,92212183),(92205929,92212183),
                  (92202912,92203242),(92203361,92204127),(92202912,92204127),
                  (92213713,92214350),(92213707,92214350)],
}


def cassette(gaps, edges):
    left, right, skip = edges
    if skip in gaps and not ({left,right} & gaps):
        return "bypassed"
    if {left,right} <= gaps and skip not in gaps:
        return "retained"
    return "unresolved"


def alignment_gaps(start, cigar, seq):
    ref = start
    query = 0
    gaps = {}
    ops = [(int(n), op) for n, op in re.findall(r"(\d+)([MIDNSHP=X])", cigar)]
    for i, (n, op) in enumerate(ops):
        if op == "N":
            flank = 0
            if 0 < i < len(ops)-1 and ops[i-1][1] in "M=X" and ops[i+1][1] in "M=X":
                flank = min(ops[i-1][0], ops[i+1][0])
            gaps[ref,ref+n] = (flank,seq[query-8:query+8] if flank >= 8 else "")
        if op in "MDN=X":
            ref += n
        if op in "MIS=X":
            query += n
    assert query == len(seq)
    return gaps


def main():
    signatures = pd.read_table(SRC/"mouse_junction_signatures.tsv")
    words = dict(zip(signatures.event, signatures.genomic_forward_8plus8))
    cds = pd.read_table(SRC/"mouse_complete_cds_signatures.tsv")
    form382, = cds.loc[cds.aa.eq(382),"genomic_forward_cds"]
    protein382 = translate(reverse_complement(form382))
    assert len(protein382) == 383 and protein382.startswith("M") and protein382.endswith("*")
    events = ["99_left","99_right","99_skip","119_left","119_right","119_skip","reference","alternative"]
    records = []
    sources = pd.read_table(SRC/"independent_mouse_alignments.tsv")
    with zipfile.ZipFile(SRC/"independent_mouse_locus_sam.zip") as archive:
        assert sorted(archive.namelist()) == sorted(sources.member)
        for sample in sources.itertuples():
            target = EDGES[sample.method]
            chrom = "chr5" if sample.method == "native" else "5"
            for line in archive.read(sample.member).decode().splitlines():
                if line.startswith("@"):
                    continue
                v = line.split("\t")
                if int(v[1]) & 3844 or int(v[4]) < 30 or v[2] != chrom:
                    continue
                gaps = alignment_gaps(int(v[3])-1, v[5], v[9])
                if not gaps:
                    continue
                result = dict(sample=sample.sample,method=sample.method,record=v[0],
                              mapq=int(v[4]),aligned_left0=int(v[3])-1,first_intron_left0=min(gaps)[0])
                for flank in (0,4,8):
                    kept = {edge for edge,(margin,_) in gaps.items() if margin >= flank}
                    result[f"exon119_anchor{flank}"] = cassette(kept, target[3:6])
                kept = {e for e,(margin,_) in gaps.items() if margin >= 8}
                exact = {edge for label,edge in zip(events,target) if edge in kept and gaps[edge][1] == words[label]}
                result["exon99"] = cassette(kept,target[:3])
                result["exon119_exact8"] = cassette(exact,target[3:6])
                result["acceptor"] = next((name for name,edge in zip(events[-2:],target[-2:]) if edge in kept),"unresolved")
                result["exact_cds_aa"] = ",".join(str(r.aa) for r in cds.itertuples() if r.genomic_forward_cds in v[9])
                query = reverse_complement(v[9])
                result["encodes_exact_382_and_stop"] = any(protein382 in translate(query[i:]) for i in range(3))
                records.append(result)
    df = pd.DataFrame(records)
    assert not df.duplicated(["sample","record"]).any()
    df.to_csv(SRC/"independent_mouse_records.tsv.gz", index=False, sep="\t")
    stats = []
    for sample in sources.itertuples():
        s = df[df["sample"].eq(sample.sample)]
        for threshold in ("anchor0","anchor4","anchor8","exact8"):
            calls = s["exon119_"+threshold]
            stats.append([sample.method,sample.sample,threshold,len(s),*(int(calls.eq(x).sum()) for x in ("retained","bypassed","unresolved"))])
    pd.DataFrame(stats,columns=["method","sample","rule","spliced_primary","retained","bypassed","unresolved"]).to_csv(
        SRC/"independent_mouse_counts.tsv",sep="\t",index=False)
    print(df.groupby(["method","exon119_anchor8"]).agg(records=("record","size"),inputs=("sample","nunique")))
    print(df.loc[df.exon119_anchor8.eq("bypassed")].groupby(["exon99","exon119_exact8","acceptor","exact_cds_aa"]).agg(records=("record","size"),inputs=("sample","nunique")))


if __name__ == "__main__":
    main()

