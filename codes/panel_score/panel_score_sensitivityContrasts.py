import numpy as np
import pandas as pd


def sensitivity_contrasts(pair_rows, dataset, seed):
    """Compare gains on the identical pairs across assay-depth, feature-ablation and guide checks."""
    one = pair_rows.loc[pair_rows.seed.eq(seed)]
    reference = one.loc[one.scenario.eq("mixed")].set_index("pair_id", verify_integrity=True)
    comparisons = [("full_minus_quarter", reference, one.loc[one.scenario.eq("quarter_center")]),
                   ("both_minus_glycolysis_only", reference, one.loc[one.scenario.eq("glycolysis_only")]),
                   ("both_minus_g1s_only", reference, one.loc[one.scenario.eq("g1s_only")]),
                   ("basic_parents_minus_family_parents", reference, one.loc[one.scenario.eq("family_parents")])]
    if dataset == "wessels":
        ref = one.loc[one.scenario.eq("matched_mixed")].set_index("pair_id", verify_integrity=True)
        guide = one.loc[one.scenario.isin(["guide_primary","guide_swapped"])].groupby("pair_id").mean(numeric_only=True)
        comparisons.append(("matched_mixed_minus_opposite_guides", ref, guide.reset_index()))
    records = []
    for label, left, right_frame in comparisons:
        right = right_frame.set_index("pair_id", verify_integrity=True).sort_index()
        if set(left.index) != set(right.index):
            raise ValueError(f"Compare the same pairs before calculating {label}.")
        left = left.reindex(right.index)
        n = len(right)
        rng = np.random.default_rng(4480)
        draws = rng.integers(n, size=(4000,n))
        for model in ("ridge","ensemble"):
            left_gain = left[model+"_singles"] - left[model+"_measured"]
            right_gain = right[model+"_singles"] - right[model+"_measured"]
            difference = (left_gain-right_gain).to_numpy()
            low, high = np.percentile(difference[draws].mean(axis=1),[2.5,97.5])
            records.append(dict(dataset=dataset, model=model, comparison=label, n_pairs=n,
                                first_gain=left_gain.mean(), second_gain=right_gain.mean(),
                                gain_difference=difference.mean(), ci_low=low, ci_high=high))
    return pd.DataFrame(records)
