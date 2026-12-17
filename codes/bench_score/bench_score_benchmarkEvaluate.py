import numpy as np
import pandas as pd

from .benchmark_gene_ridge import benchmark_gene_ridge
from .benchmark_metrics import benchmark_metrics


LABELS = {"cdse_ridge": "CDSE gene-wise ridge", "additive_model": "Additive", "no_change": "No change",
          "scgpt": "scGPT", "scfoundation": "scFoundation", "gears": "GEARS", "cpa": "CPA",
          "uce": "UCE", "geneformer": "Geneformer", "scbert": "scBERT"}
KEYS = ["seed", "method", "perturbation", "train"]


def benchmark_evaluate(profiles, splits, source, archived=None):
    """Fit on 62 training doubles per split and check every available reference score before ranking."""
    if profiles.shape != (225, 1000) or not profiles.index.is_unique or not profiles.columns.is_unique:
        raise ValueError("Expected 225 unique conditions and 1,000 unique readout genes.")
    if set(splits.seed) != set(range(1, 6)) or not np.isfinite(profiles.to_numpy()).all():
        raise ValueError("Expected five splits and finite observed profiles.")
    control = profiles.loc["ctrl"].to_numpy()
    if np.any(np.diff(control) > 0):
        raise ValueError("Gene order must follow decreasing control expression.")
    rows, deviations = [], []
    for seed, part in splits.groupby("seed"):
        if not part.perturbation.is_unique or set(part.perturbation) != set(profiles.index):
            raise ValueError("Every condition must appear once per split.")
        pair = part.loc[~part.perturbation.str.contains("ctrl", regex=False)].copy()
        if pair.train.value_counts().to_dict() != {"train": 62, "test": 31, "val": 31}:
            raise ValueError("Expected the published 62/31/31 double split.")
        if not part[~part.index.isin(pair.index)].train.eq("train").all():
            raise ValueError("Control and all singles must belong to training.")
        train = pair.train.eq("train").to_numpy()
        query = pair.loc[~train].copy()
        parents = pair.perturbation.str.split("+", expand=True, regex=False)
        a, b = [profiles.loc[parents[j] + "+ctrl"].to_numpy() - control for j in [0, 1]]
        y_fit = profiles.loc[pair.loc[train, "perturbation"]].to_numpy() - control
        delta = benchmark_gene_ridge(a[train], b[train], y_fit, a[~train], b[~train])
        truth = profiles.loc[query.perturbation].to_numpy()
        predictions = {"cdse_ridge": control + delta, "no_change": np.broadcast_to(control, truth.shape)}
        additive = control + a[~train] + b[~train]
        if archived is not None:
            for method in LABELS.keys() - predictions.keys():
                predictions[method] = archived[f"{seed}-{method}"]
            np.testing.assert_allclose(predictions["additive_model"], additive, atol=2e-6, rtol=0)
        for method, pred in predictions.items():
            l2, corr = benchmark_metrics(pred, truth, control)
            rows.append(query.assign(method=method, l2=l2, pearson_delta=corr))
        deviations.append(np.abs(benchmark_metrics(additive, truth, control)[0] -
                                 source[(source.seed == seed) & (source.method == "additive_model")]
                                 .set_index("perturbation").loc[query.perturbation, "l2"].to_numpy()))
    local = pd.concat(rows, ignore_index=True)
    check = local[local.method != "cdse_ridge"].merge(source[source.method.isin(local.method)],
                                                     on=KEYS, how="outer", validate="one_to_one", indicator=True)
    if not check._merge.eq("both").all() or len(check) != (2790 if archived is not None else 310):
        raise ValueError("Archived predictions and source sheets use different rows.")
    for metric in ("l2", "pearson_delta"):
        np.testing.assert_allclose(check[metric + "_x"], check[metric + "_y"], atol=1e-10, rtol=0)
    if np.max(deviations) > 1e-5:
        raise ValueError("Reconstructed addition does not agree with the published scores.")
    scores = pd.concat([source, local[local.method == "cdse_ridge"]], ignore_index=True)
    if set(scores.method) != set(LABELS) or scores.duplicated(KEYS).any() or len(scores) != 3100:
        raise ValueError("Incomplete benchmark roster.")
    if not scores.groupby(["seed", "perturbation", "train"]).method.nunique().eq(10).all():
        raise ValueError("Comparison requires identical evaluation rows for every method.")
    if not scores.pearson_delta.isna().eq(scores.method.eq("no_change")).all() or scores.l2.isna().any():
        raise ValueError("Only the no-change Pearson delta may be undefined.")
    audit = {"matched_source_rows": len(check), "max_additive_l2_reconstruction_error": float(np.max(deviations)),
             **{f"max_{m}_discrepancy": float((check[m + "_x"] - check[m + "_y"]).abs().max())
                for m in ("l2", "pearson_delta")}}
    return scores.sort_values(KEYS).reset_index(drop=True), audit
