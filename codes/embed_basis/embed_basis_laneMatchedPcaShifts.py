import numpy as np
import pandas as pd

from .ensemble_display import PRIMARY_PROGRAMS
from .target_rank_correlation import target_rank_correlation


def lane_matched_pca_shifts(scored: pd.DataFrame, include_predictions: bool) -> pd.DataFrame:
    """Subtract same-lane reference means from each target cell and average its program responses."""
    panels = list(PRIMARY_PROGRAMS)
    fields = ["rna_" + p for p in panels]
    if include_predictions:
        fields += ["pca_" + p for p in panels]
    records = []
    for fold, frame in scored.groupby("fold", sort=True):
        means = frame.loc[frame["role"].eq("reference_control")].groupby("gemgroup")[fields].mean()
        singles = frame.loc[frame["role"].eq("single")]
        absent = sorted(set(singles["gemgroup"]) - set(means.index))
        if absent:
            raise ValueError(f"Fold {fold} is missing reference controls in target lanes {absent}.")
        for target, group in singles.groupby("target", sort=True):
            matched = means.loc[group["gemgroup"], fields].to_numpy()
            shifts = (group[fields].to_numpy() - matched).mean(axis=0)
            for i, panel in enumerate(panels):
                row = {"target": target, "fold": fold, "panel_id": panel, "n_cells": len(group),
                       "n_lanes": group["gemgroup"].nunique(), "measured_shift": shifts[i]}
                if include_predictions:
                    rna, pca = group["rna_" + panel], group["pca_" + panel]
                    row.update(pca_shift=shifts[i + len(panels)], absolute_error=abs(shifts[i + len(panels)] - shifts[i]),
                               cell_rmse=np.sqrt(np.square(rna.to_numpy() - pca.to_numpy()).mean()),
                               within_target_spearman=target_rank_correlation(rna, pca))
                records.append(row)
    return pd.DataFrame(records)
