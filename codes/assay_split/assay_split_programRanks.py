import numpy as np
import pandas as pd


def program_ranks(programs, decisions, splits, scored):
    """Rank by confirmed responses per eligible pair and retain ties and zero-count programs."""
    common = ["seed", "program_id"]
    schedule = pd.MultiIndex.from_product([sorted(scored.seed.unique()), programs.program_id], names=common)
    by_seed = splits.groupby(common).agg(confirmed=("confirmed", "sum"),
                                         half_cutoff_confirmed=("half_cutoff_confirmed", "sum"))
    by_seed = by_seed.reindex(schedule, fill_value=0).reset_index()
    seed_counts = by_seed.groupby("program_id").confirmed.agg(seed_min="min", seed_median="median", seed_max="max")
    evidence = decisions.assign(
        confirmed_above=decisions.confirmed & decisions.direction.eq("above"),
        confirmed_below=decisions.confirmed & decisions.direction.eq("below"),
        one_half=decisions.n_halves_passing.eq(1), neither_half=decisions.n_halves_passing.eq(0),
        full_above=decisions.direction.eq("above"), full_below=decisions.direction.eq("below"))
    count_cols = ["candidates", "full_above", "full_below", "confirmed", "confirmed_above", "confirmed_below",
                  "one_half", "neither_half", "sign_agreement", "half_cutoff_confirmed",
                  "stable_8_of_10", "confirmed_and_stable_8_of_10"]
    counts = evidence.assign(candidates=1).groupby("program_id")[count_cols].sum()
    eligible = scored.groupby("program_id").pair_id.nunique().rename("eligible_pairs")
    ranks = programs.set_index("program_id").join([eligible, counts, seed_counts])
    ranks[count_cols] = ranks[count_cols].fillna(0).astype(int)
    ranks["prevalence"] = ranks.confirmed / ranks.eligible_pairs
    ranks["retention"] = ranks.confirmed / ranks.candidates.replace(0, np.nan)
    ranks["median_confirmed_weakest_ratio"] = evidence.loc[evidence.confirmed].groupby("program_id").weakest_ratio.median()
    ranks["rank"] = ranks.prevalence.rank(method="min", ascending=False).astype(int)
    ranks = ranks.reset_index().assign(alphabetical=lambda r: r.endpoint_label.str.casefold())
    ranks = ranks.sort_values(["rank", "alphabetical", "program_id"]).drop(columns="alphabetical")
    front = ["rank", "program_id", "endpoint_label", "eligible_pairs", "candidates", "confirmed", "confirmed_above",
             "confirmed_below", "prevalence", "retention"]
    return ranks[front + [name for name in ranks if name not in front]], by_seed
