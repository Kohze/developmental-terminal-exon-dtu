"""Recount splice routes in the screened G3bp2 terminal region from aligned ends."""
from pathlib import Path

import pandas as pd
from statsmodels.stats.contingency_tables import StratifiedTable


SOURCE = Path(__file__).resolve().parents[1] / "source_data"
# One-based PolyASite representatives on the negative strand, in transcript order.
REGIONS = {
    "2.0": {"proximal": "5:92054499:-", "middle": "5:92053716:-"},
    "3.0": {"proximal": "chr5:92054499:-", "middle": "chr5:92053714:-"},
}


def main():
    reads = pd.read_table(SOURCE / "g3bp2_alignment_ends.tsv.gz")
    atlas = pd.read_table(SOURCE / "g3bp2_polyasite_clusters.tsv", dtype={"version": str})
    manifest = pd.read_table(SOURCE / "G3bp2_by_file.tsv").set_index("file")
    saved = pd.read_table(SOURCE / "g3bp2_polyasite_by_file.tsv", dtype={"version": str})
    saved = saved.set_index(["version", "cluster", "file"]).sort_index()
    assert not reads.duplicated(["file", "read"]).any()
    assert set(reads.file) == set(manifest.index)
    assert set(reads.route) == {"include", "skip"}
    assert (atlas.start.lt(92055053) & atlas.stop.gt(92051500)).all()
    summaries = []
    for version, intervals in atlas.groupby("version"):
        counts = {}
        same_file_counts = []
        pooled_support = 0
        for region in intervals.itertuples():
            inside = reads.end_3prime.ge(region.start) & reads.end_3prime.lt(region.stop)
            table = reads.loc[inside].groupby(["file", "route"]).size().unstack(fill_value=0)
            table = table.reindex(index=manifest.index, columns=["include", "skip"], fill_value=0)
            table = table.astype("int64")
            pd.testing.assert_frame_equal(
                table.sort_index(), saved.loc[(version, region.cluster)], check_names=False
            )
            counts[region.cluster] = table
            pooled_support += int(table.sum().gt(0).all())
            same_file_counts.append(int(table.gt(0).all(axis=1).sum()))

        proximal = counts[REGIONS[version]["proximal"]]
        middle = counts[REGIONS[version]["middle"]]
        strata = [[middle.loc[f].tolist(), proximal.loc[f].tolist()] for f in manifest.index]
        estimate = StratifiedTable(strata, shift_zeros=False)
        lower, upper = estimate.oddsratio_pooled_confint()
        mi, ms = middle.sum()
        pi, ps = proximal.sum()
        hippocampus = manifest.tissue.eq("hippocampus")
        summaries.append({
            "version": version,
            "screened_intervals": len(intervals),
            "both_routes_pooled": pooled_support,
            "both_routes_in_any_file": sum(n >= 1 for n in same_file_counts),
            "both_routes_in_at_least_11_files": sum(n >= 11 for n in same_file_counts),
            "files": len(strata),
            "middle_cluster": REGIONS[version]["middle"],
            "proximal_cluster": REGIONS[version]["proximal"],
            "middle_include": mi, "middle_skip": ms,
            "proximal_include": pi, "proximal_skip": ps,
            "middle_hippocampal_reads": middle.loc[hippocampus].sum().sum(),
            "proximal_hippocampal_reads": proximal.loc[hippocampus].sum().sum(),
            "pooled_inclusion_OR": mi * ps / (ms * pi),
            "file_MH_inclusion_OR": estimate.oddsratio_pooled,
            "file_MH_95_lower": lower, "file_MH_95_upper": upper,
        })
    pd.DataFrame(summaries).to_csv(SOURCE / "terminal_region_audit.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
