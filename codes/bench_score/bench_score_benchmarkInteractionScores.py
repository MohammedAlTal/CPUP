import numpy as np
import pandas as pd

from .benchmark_evaluate import LABELS
from .benchmark_gene_ridge import benchmark_gene_ridge
from .benchmark_recall import benchmark_recall


# Exact observed residuals corresponding to the authors' printed local-FDR boundaries.
LOWER = -0.21388566493988037
UPPER = 0.20170366764068604


def benchmark_interaction_scores(profiles, splits, reference, archived=None):
    """Compare gene-wise nonadditivity rankings with the archived Figure 1c curves."""
    target = reference.pivot(index="method", columns="fdp", values="tpr")
    if set(target.index) != set(LABELS) - {"cdse_ridge", "additive_model"} or target.shape != (8, 101):
        raise ValueError("Expected eight published interaction curves and 101 coordinates.")
    grid = np.arange(101) / 100
    np.testing.assert_allclose(target.columns, grid, atol=1e-14, rtol=0)
    control = profiles.loc["ctrl"].to_numpy()
    curves, counts = [], []
    for seed, part in splits.groupby("seed"):
        pair = part[~part.perturbation.str.contains("ctrl", regex=False)]
        fit = pair.train.eq("train").to_numpy()
        if len(pair) != 124 or fit.sum() != 62 or not pair.perturbation.is_unique:
            raise ValueError("Unexpected benchmark split.")
        parents = pair.perturbation.str.split("+", expand=True, regex=False)
        a, b = [profiles.loc[parents[j] + "+ctrl"].to_numpy() - control for j in [0, 1]]
        y_fit = profiles.loc[pair.loc[fit, "perturbation"]].to_numpy() - control
        forecast = control + benchmark_gene_ridge(a[fit], b[fit], y_fit, a[~fit], b[~fit])
        # The archived additive model sums the two deltas into a float32 control in order.
        ref = control.astype(np.float32) + a[~fit].astype(np.float32) + b[~fit].astype(np.float32)
        observed = profiles.loc[pair.perturbation].to_numpy()
        if seed == 1:
            raw = observed - ((a + control) + (b + control) - control)
            if ((raw < LOWER) | (raw > UPPER)).sum() != 5035 or not (raw == LOWER).any() or not (raw == UPPER).any():
                raise ValueError("Published nonadditive counts or threshold residuals disagree.")
        diff = observed[~fit] - ref
        labels = (diff < LOWER) | (diff > UPPER)
        counts.append(int(labels.sum()))
        methods = {"cdse_ridge": forecast, "no_change": control}
        if archived is not None:
            np.testing.assert_array_equal(archived[f"{seed}-additive_model"], ref)
            for method in target.index.drop("no_change"):
                methods[method] = archived[f"{seed}-{method}"]
        for method, prediction in methods.items():
            recall = benchmark_recall(prediction - ref, labels)
            curves.append(pd.DataFrame({"seed": seed, "method": method, "fdp": grid, "tpr": recall}))
    detailed = pd.concat(curves, ignore_index=True)
    mean = detailed.groupby(["method", "fdp"]).tpr.mean().unstack()
    checked = mean.drop(index="cdse_ridge")
    error = np.abs(checked.to_numpy() - target.loc[checked.index].to_numpy())
    if not np.isfinite(error).all() or error.max() > 1e-10:
        raise ValueError("Published interaction curves failed to reproduce.")
    merged = reference.copy()
    merged["fdp"] = merged.fdp.round(2)
    merged = pd.concat([merged, pd.DataFrame({"method": "cdse_ridge", "fdp": grid,
                                             "tpr": mean.loc["cdse_ridge"].to_numpy()})])
    merged["rank"] = merged.groupby("fdp").tpr.rank(ascending=False, method="min").astype(int)
    audit = {"n_complete_labels": 5035, "n_complete_coordinates": 124000,
             "n_heldout_labels_per_split": counts, "lower": LOWER, "upper": UPPER,
             "verified_curve_points": int(error.size), "max_discrepancy": float(error.max())}
    return merged.sort_values(["fdp", "rank", "method"]), audit
