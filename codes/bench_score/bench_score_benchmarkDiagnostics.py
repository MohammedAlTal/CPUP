import numpy as np
import pandas as pd

from .benchmark_metrics import benchmark_metrics
from .fit_ridge_fold import RIDGE_PENALTY


def benchmark_diagnostics(profiles, splits, scores):
    """Measure how much simple calibration explains and resample all appearances of each pair together."""
    rows = []
    control = profiles.loc["ctrl"].to_numpy()
    for seed, part in splits.groupby("seed"):
        pair = part[~part.perturbation.str.contains("ctrl", regex=False)]
        fit = pair.train.eq("train").to_numpy()
        parents = pair.perturbation.str.split("+", expand=True, regex=False)
        x = sum(profiles.loc[parents[k] + "+ctrl"].to_numpy() - control for k in [0, 1])
        y = profiles.loc[pair.loc[fit, "perturbation"]].to_numpy() - control
        fitted, query = x[fit], x[~fit]
        global_slope = np.sum(fitted * y) / np.sum(fitted ** 2)
        denom = np.sum(fitted ** 2, axis=0)
        slopes = np.divide(np.sum(fitted * y, axis=0), denom, out=np.ones_like(denom), where=denom > 0)
        # The one-feature ridge coefficient is shrunk toward a slope of one.
        xc = fitted - fitted.mean(axis=0)
        denom = np.sum(xc ** 2, axis=0) * (1 + RIDGE_PENALTY)
        coefficient = np.divide(np.sum(xc * (y - fitted), axis=0), denom, out=np.zeros_like(denom),
                                where=np.ptp(fitted, axis=0) > 0)
        alternatives = {
            "global_calibration": query * global_slope,
            "gene_calibration": query * np.clip(slopes, 0, 2),
            "sum_only_ridge": query + (y - fitted).mean(axis=0) + (query - fitted.mean(axis=0)) * coefficient,
        }
        observed = profiles.loc[pair.loc[~fit, "perturbation"]].to_numpy()
        for method, estimate in alternatives.items():
            l2, corr = benchmark_metrics(control + estimate, observed, control)
            rows.append(pair.loc[~fit].assign(method=method, l2=l2, pearson_delta=corr))
    diagnostic = pd.concat(rows, ignore_index=True)
    table = pd.concat([diagnostic, scores[scores.method.isin(["cdse_ridge", "additive_model"])]])
    summary = table.groupby("method", as_index=False)[["l2", "pearson_delta"]].mean()
    draws = np.random.default_rng(4548)
    groups = sorted(table.perturbation.unique())
    index = draws.integers(len(groups), size=(10000, len(groups)))
    contrasts = []
    for metric in ("l2", "pearson_delta"):
        matrix = table.pivot(index=["perturbation", "seed"], columns="method", values=metric)
        for other in matrix.columns.drop("cdse_ridge"):
            delta = matrix["cdse_ridge"] - matrix[other]
            blocks = delta.groupby(level=0).agg(["sum", "count"]).loc[groups]
            sampled = blocks["sum"].to_numpy()[index].sum(axis=1) / blocks["count"].to_numpy()[index].sum(axis=1)
            lo, hi = np.quantile(sampled, [0.025, 0.975])
            sign = -1 if metric == "l2" else 1
            contrasts.append({"metric": metric, "first": "cdse_ridge", "second": other,
                              "mean_difference": delta.mean(), "lower_95": lo, "upper_95": hi,
                              "first_wins_rows": (sign * delta > 0).sum(),
                              "first_wins_splits": (sign * delta.groupby(level=1).mean() > 0).sum(),
                              "equal_pair_difference": (blocks["sum"] / blocks["count"]).mean()})
    return {"diagnostics.csv": summary, "contrasts.csv": pd.DataFrame(contrasts),
            "diagnostic-scores.csv": diagnostic.sort_values(["seed", "method", "perturbation"])}
