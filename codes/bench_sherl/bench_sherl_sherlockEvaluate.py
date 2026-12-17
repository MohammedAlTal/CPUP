import math
import random

import numpy as np
import pandas as pd

from .benchmark_gene_ridge import benchmark_gene_ridge


def sherlock_evaluate(profiles, annotations, reported):
    """Replay the lab split, fit gene-wise ridge on 109 doubles, and score the pooled 22-pair endpoint."""
    labels, genes = profiles["labels"], profiles["genes"]
    data = pd.DataFrame(profiles["effects"].astype(float), index=labels, columns=genes)
    counts = pd.Series(profiles["n_cells"], index=labels)
    if (data.shape != (237, 3270) or not data.index.is_unique or not data.columns.is_unique
            or not np.isfinite(data.values).all() or data.loc["control"].ne(0).any()
            or counts.sum() != 111255 or counts.min() <= 0):
        raise ValueError("Expected 111,255 cells and 237 finite control-centered profiles.")
    classes = annotations.copy()
    classes["combination"] = ["+".join(sorted(s.split("+"))) for s in classes.combination]
    classes["genetic_interaction"] = classes.genetic_interaction.str.strip()
    if classes.combination.nunique() != len(classes) or len(classes) != 88 or classes.genetic_interaction.nunique() != 8:
        raise ValueError("Expected all 88 interaction labels in their eight original strata.")
    rng = random.Random(42)
    held = set()
    for _, group in classes.groupby("genetic_interaction", sort=True):
        held.update(rng.sample(list(group.combination), math.ceil(.2 * len(group))))
    pairs = pd.Index([s for s in labels if "+" in s])
    test = pairs.isin(held)
    singles = set(labels) - set(pairs) - {"control"}
    if (len(held) != 22 or len(pairs) != 131 or len(singles) != 105 or test.sum() != 22
            or counts.loc[pairs[test]].sum() != 6629 or counts.drop(index=pairs[test]).sum() != 104626):
        raise ValueError("Held-out pairs or cell counts differ from the lab release.")
    split = pd.DataFrame({"combination": pairs, "group": np.where(test, "held_out", "train"),
                          "cells": counts.loc[pairs].to_numpy()})
    parents = pairs.str.split("+", expand=True, regex=False)
    a, b = [data.loc[parents.get_level_values(k)].to_numpy() for k in [0, 1]]
    if not set(parents.get_level_values(0)).union(parents.get_level_values(1)) <= singles:
        raise ValueError("Every pair requires two measured parent singles.")
    ridge = benchmark_gene_ridge(a[~test], b[~test], data.loc[pairs[~test]].to_numpy(), a[test], b[test])
    observed = data.loc[pairs[test]].to_numpy()
    predictions = {"cdse_ridge": ridge, "additive_model": a[test] + b[test]}
    records, individual = [], []
    for method, pred in predictions.items():
        if pred.shape != (22, 3270) or not np.isfinite(pred).all():
            raise ValueError("A forecast is missing a held-out pair or gene.")
        r = np.corrcoef(observed.ravel(), pred.ravel())[0, 1]
        records.append((method, r, "local fit" if method == "cdse_ridge" else "local sum"))
        for pair, obs, estimate in zip(pairs[test], observed, pred, strict=True):
            individual.append((pair, method, counts.at[pair], np.corrcoef(obs, estimate)[0, 1]))
    paper = reported.loc[reported.source.eq("manuscript")]
    tutorial = reported.loc[reported.source.eq("tutorial")]
    if (len(reported) != 6 or set(paper.run) != {1, 2, 3, 4, 5} or len(tutorial) != 1
            or not reported.pooled_pearson.between(-1, 1).all()):
        raise ValueError("Expected five manuscript runs and one separate tutorial example.")
    records.append(("sherlock", paper.pooled_pearson.mean(), "lab notebook, mean of 5 runs"))
    scores = pd.DataFrame(records, columns=["method", "pooled_pearson", "source"])
    scores["rank"] = scores.pooled_pearson.rank(ascending=False, method="min").astype(int)
    pairwise = pd.DataFrame(individual, columns=["combination", "method", "cells", "within_pair_pearson"])
    return scores.sort_values("rank"), pairwise, split, predictions
