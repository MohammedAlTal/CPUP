import numpy as np
import pandas as pd


COMPARISONS = {"common_log": ["log_on_log", "linear_on_log"],
               "native": ["archived_log", "linear_on_cpm"],
               "common_cpm": ["log_on_cpm", "linear_on_cpm"],
               "strict": ["log_on_log", "linear_on_log", "log_on_cpm", "linear_on_cpm"]}


def persistent_events(labels):
    """Record event identities, overlap and rank within each direction using the weakest cutoff exceedance."""
    counts, identifiers = [], []
    for comparison, names in COMPARISONS.items():
        for role, group in labels.groupby("role", sort=True):
            directions = group[[name + "_direction" for name in names]]
            reference = directions.iloc[:, 0]
            others = directions.iloc[:, 1:]
            for direction, reverse in [("above", "below"), ("below", "above")]:
                selected = reference.eq(direction)
                matches = selected & others.eq(direction).all(axis=1)
                opposite = others.eq(reverse).any(axis=1)
                ordinary = others.eq("ordinary").all(axis=1)
                record = {"role": role, "comparison": comparison, "direction": direction,
                          "reference_large": int(selected.sum()),
                          "n_pairs_reference_large": group.loc[selected, "pair_id"].nunique(),
                          "persistent": int(matches.sum()), "n_pairs_persistent": group.loc[matches, "pair_id"].nunique(),
                          "n_programs_persistent": group.loc[matches, "program_id"].nunique(),
                          "n_persistent_clipped": int(group.loc[matches, "any_clipped"].sum()),
                          "reference_only_ordinary": int((selected & ordinary).sum()),
                          "reference_flips": int((selected & opposite).sum()),
                          "reference_other_mixed": int((selected & ~matches & ~opposite & ~ordinary).sum())}
                if len(names) == 2:
                    comp = others.iloc[:, 0].eq(direction)
                    record.update(comparison_large=int(comp.sum()),
                                  n_pairs_comparison_large=group.loc[comp, "pair_id"].nunique(),
                                  comparison_only_ordinary=int((comp & reference.eq("ordinary")).sum()),
                                  comparison_flips=int((comp & reference.eq(reverse)).sum()))
                counts.append(record)
                chosen = group.loc[matches].copy()
                residuals = chosen[[name + "_residual" for name in names]].abs().to_numpy()
                cutoffs = chosen[[name + "_cutoff" for name in names]].to_numpy()
                ratios = np.divide(residuals, cutoffs, out=np.full_like(residuals, np.inf), where=cutoffs > 0)
                chosen["min_cutoff_ratio"] = ratios.min(axis=1)
                chosen = chosen.sort_values(["min_cutoff_ratio", "pair_id", "program_id"], ascending=[False, True, True])
                identifiers.append(chosen.assign(comparison=comparison, direction=direction, rank=np.arange(1, len(chosen)+1)))
    named = pd.concat(identifiers, ignore_index=True)
    leading = ["role", "comparison", "direction", "rank", "pair_id", "program_id",
               "endpoint_label", "min_cutoff_ratio", "any_clipped"]
    return pd.DataFrame(counts), named[leading + [col for col in named if col not in leading]]
