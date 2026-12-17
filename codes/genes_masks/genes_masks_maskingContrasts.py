from itertools import combinations

import numpy as np
import pandas as pd

from .ensemble_display import PRIMARY_PROGRAMS
from .masking_statistics import masking_statistics


def masking_contrasts(predictions, draws=5000, seed=4543):
    """Resample all methods on the same targets and compare marker removal with both controls."""
    masks = ["unmasked", "markers", "random_01", "random_02", "random_03"]
    key = ["target", "panel_id"]
    if (len(predictions) != 4200 or predictions.duplicated(["model", "mask", *key]).any()
            or predictions.groupby(key).measured_shift.nunique().ne(1).any()
            or predictions.groupby("target").fold.nunique().ne(1).any()):
        raise ValueError("All ten arms must share the same 105 targets, RNA labels and folds.")
    rna = predictions.drop_duplicates(key).pivot(index="target", columns="panel_id", values="measured_shift")
    index = np.random.default_rng(seed).integers(0, len(rna), size=(draws, len(rna)))
    samples = np.vstack((np.arange(len(rna)), index))
    records = []
    for model in ("pca", "scgpt"):
        subset = predictions.loc[predictions.model.eq(model)]
        all_shifts = subset.pivot(index="target", columns=["mask", "panel_id"], values="predicted_shift")
        frames = [rna, *(all_shifts[mask] for mask in masks)]
        values = np.stack([f.loc[rna.index, list(PRIMARY_PROGRAMS)].to_numpy().T for f in frames])
        if values.shape != (6, 4, 105) or not np.isfinite(values).all():
            raise ValueError("Incomplete or non-finite recovery results.")
        stats = {}
        for start in range(0, len(samples), 128):
            batch = np.take(values, samples[start:start+128], axis=-1).transpose(2, 0, 1, 3)
            for metric, result in masking_statistics(batch).items():
                stats.setdefault(metric, []).append(result)
        for metric, pieces in stats.items():
            estimates = np.concatenate(pieces, axis=0)
            labels = (list(combinations(PRIMARY_PROGRAMS, 2)) if estimates.shape[-1] == 6
                      else [(program, "self") for program in PRIMARY_PROGRAMS])
            if metric != "signed_edge_rho":
                estimates = np.concatenate((estimates, estimates.mean(axis=-1, keepdims=True)), axis=-1)
                labels.append(("overall", "overall"))
            base, markers, random = estimates[:, 0], estimates[:, 1], estimates[:, 2:].mean(axis=1)
            for name, delta in (("markers_minus_random", markers - random),
                                ("markers_minus_unmasked", markers - base),
                                ("random_minus_unmasked", random - base)):
                lower, upper = np.quantile(delta[1:], [.025, .975], axis=0)
                for j, (a, b) in enumerate(labels):
                    records.append({"model": model, "metric": metric, "contrast": name, "program_a": a,
                                    "program_b": b, "estimate": delta[0, j], "lower_95": lower[j],
                                    "upper_95": upper[j], "draws": draws, "seed": seed})
    return pd.DataFrame(records)
