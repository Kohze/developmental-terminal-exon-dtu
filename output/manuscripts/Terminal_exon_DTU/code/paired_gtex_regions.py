"""Compare the two specified GTEx regions in identical donors and at matched junction depth."""
from math import comb
from pathlib import Path

import numpy as np
import pandas as pd

SRC = Path(__file__).resolve().parents[1] / "source_data"
REGIONS = {"BA9":"Brain - Frontal Cortex (BA9)","hippocampus":"Brain - Hippocampus"}
ANCHORS = {"lower_coordinate":"left119","higher_coordinate":"right119"}
DEPTH = 20


def detect_two(bypass, inclusion):
    """Exact P(at least two bypass reads) in a draw of DEPTH junction reads without replacement."""
    total = comb(bypass+inclusion, DEPTH)
    fewer_than_two = comb(inclusion, DEPTH) + bypass*comb(inclusion, DEPTH-1)
    return (total-fewer_than_two)/total


def paired_intervals(pair):
    """Resample the same donor pairs jointly across the two anchors and measurements."""
    keys = [(anchor,metric) for anchor in ANCHORS for metric in ("bypass_fraction","probability_2_at20")]
    differences = np.column_stack([
        pair[f"BA9_{anchor}_{metric}"] - pair[f"hippocampus_{anchor}_{metric}"]
        for anchor,metric in keys
    ])
    n = len(pair)
    rng = np.random.default_rng(20261210)
    draws = np.empty((50_000,len(keys)))
    for start in range(0,len(draws),1_000):
        indices = rng.integers(0,n,size=(1_000,n))
        draws[start:start+1_000] = differences[indices].mean(axis=1)
    limits = np.percentile(draws,[2.5,97.5],axis=0).T
    return dict(zip(keys,limits))


def main():
    raw = pd.read_table(SRC/"gtex_selected_donor_regions.tsv.gz")
    assert not raw.duplicated(["SUBJID","SMTSD"]).any()
    assert raw.local_depth.equals(raw[["left119","right119"]].min(axis=1)+raw.skip119)
    eligible = raw.loc[raw.local_depth.ge(DEPTH)]
    by_region = {key:eligible.loc[eligible.SMTSD.eq(name)].set_index("SUBJID") for key,name in REGIONS.items()}
    donors = by_region["BA9"].index.intersection(by_region["hippocampus"].index).sort_values()
    assert len(donors) > 0
    pair = pd.DataFrame(index=donors)
    for region,t in by_region.items():
        s = t.loc[donors]
        pair[region+"_detected"] = s.skip119.ge(2)
        pair[region+"_SAMPID"] = s.SAMPID
        pair[region+"_bypass_reads"] = s.skip119
        for anchor,col in ANCHORS.items():
            n = s.skip119+s[col]
            assert n.ge(DEPTH).all()
            pair[f"{region}_{anchor}_total"] = n
            pair[f"{region}_{anchor}_bypass_fraction"] = s.skip119/n
            pair[f"{region}_{anchor}_probability_2_at20"] = [detect_two(int(k),int(i)) for k,i in zip(s.skip119,s[col])]
    pair.to_csv(SRC/"gtex_paired_ba9_hippocampus.tsv",sep="\t")
    obs = pd.crosstab(pair.BA9_detected,pair.hippocampus_detected).reindex(index=[False,True],columns=[False,True],fill_value=0)
    obs.rename(columns={False:"hippocampus_below_two",True:"hippocampus_at_least_two"},
               index={False:"BA9_below_two",True:"BA9_at_least_two"}).to_csv(
        SRC/"gtex_paired_detection_table.tsv",sep="\t",index_label="BA9_status")
    summaries = []
    intervals = paired_intervals(pair)
    for anchor in ANCHORS:
        for metric in ("total","bypass_fraction","probability_2_at20"):
            a,b = (pair[f"{region}_{anchor}_{metric}"] for region in REGIONS)
            interval = intervals.get((anchor,metric),(np.nan,np.nan))
            summaries.append([anchor,metric,len(pair),a.mean(),b.mean(),(a-b).mean(),*interval])
            assert np.isclose((a-b).mean(),a.mean()-b.mean())
    out = pd.DataFrame(summaries,columns=["anchor","metric","paired_donors","BA9_mean","hippocampus_mean",
                                           "paired_difference_BA9_minus_hippocampus","paired_difference_ci95_low",
                                           "paired_difference_ci95_high"])
    out.to_csv(SRC/"gtex_paired_anchor_summary.tsv",index=False,sep="\t")
    print(obs)
    print(out.to_string(index=False))


if __name__ == "__main__":
    main()
