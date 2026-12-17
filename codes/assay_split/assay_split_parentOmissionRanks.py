"""Check how much the measured program ranks depend on pairs containing each perturbation parent."""

import argparse
from pathlib import Path

import pandas as pd


def parent_omission_ranks(pairs, ranking, confirmed):
    """Omit each parent in turn and recompute the prevalence and shared ranks of the fixed calls."""
    pairs = pairs[["pair_id", "target_a", "target_b"]].drop_duplicates().set_index("pair_id", verify_integrity=True)
    programs = ranking.set_index("program_id", verify_integrity=True)
    hits = pd.crosstab(confirmed.pair_id, confirmed.program_id).reindex(index=pairs.index, columns=programs.index,
                                                                      fill_value=0)
    if (hits.gt(1).any().any() or int(hits.sum().sum()) != len(confirmed)
            or not hits.sum().equals(programs.confirmed) or not programs.eligible_pairs.eq(len(pairs)).all()):
        raise ValueError("The eligible pairs and confirmed responses must reproduce the full ranking.")
    records = []
    for parent in sorted(set(pairs.target_a) | set(pairs.target_b)):
        keep = ~pairs.eq(parent).any(axis=1)
        counts = hits.loc[keep].sum()
        records.append(pd.DataFrame({"omitted_parent": parent, "remaining_pairs": int(keep.sum()),
                                     "confirmed": counts, "prevalence": counts / keep.sum(),
                                     "rank": counts.rank(method="min", ascending=False).astype(int)}))
    return pd.concat(records).rename_axis("program_id").reset_index()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--results-dir", type=Path)
    args = parser.parse_args()
    directory = args.results_dir or args.root / "results/program_repeatability"
    parent_pairs = pd.read_csv(args.root / "results/addition_scales/program-forecasts.csv",
                               usecols=["pair_id", "target_a", "target_b"])
    output = parent_omission_ranks(parent_pairs, pd.read_csv(directory / "program-ranking.csv"),
                                   pd.read_csv(directory / "confirmed-responses.csv"))
    output.to_csv(directory / "parent-omission-ranks.csv", index=False, float_format="%.15g")
