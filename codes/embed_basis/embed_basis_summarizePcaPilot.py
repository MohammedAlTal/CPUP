from itertools import combinations

import numpy as np
import pandas as pd

from .ensemble_display import PRIMARY_PROGRAMS
from .lane_matched_pca_shifts import lane_matched_pca_shifts
from .target_rank_correlation import target_rank_correlation


def summarize_pca_pilot(
    cells: pd.DataFrame, ucell_scores: pd.DataFrame, cell_predictions: pd.DataFrame,
) -> dict[str, pd.DataFrame]:
    """Compare matched RNA and out-of-fold PCA shifts, split-half repeatability and the six correlations."""
    panels = list(PRIMARY_PROGRAMS)
    cells = cells.reset_index(drop=True)
    if len(cells) != len(ucell_scores) or cells["barcode"].duplicated().any():
        raise ValueError("Each cell needs one barcode and its four reference scores.")
    info = cells[["barcode", "target", "gemgroup", "role", "fold", "half"]].copy()
    rna = ucell_scores[panels].to_numpy(dtype=np.float64)
    if not np.isfinite(rna).all() or not np.isfinite(cell_predictions[panels].to_numpy()).all():
        raise ValueError("RNA and PCA scores must be finite.")
    if not set(info["half"]).issubset({"A", "B"}):
        raise ValueError("The measured halves must use the frozen A and B assignments.")
    info[["rna_" + p for p in panels]] = rna
    singles = info.loc[info["role"].eq("single")]
    reference = info.loc[info["role"].eq("reference_control")].drop(columns="fold")
    expected = pd.concat([singles, reference.merge(pd.DataFrame({"fold": sorted(singles["fold"].unique())}),
                                                  how="cross")], ignore_index=True)
    keys = ["barcode", "target", "gemgroup", "role", "fold"]
    scored = expected.merge(cell_predictions[keys + panels].rename(columns={p: "pca_" + p for p in panels}),
                            on=keys, how="outer", validate="one_to_one", indicator=True)
    if not scored["_merge"].eq("both").all():
        raise ValueError("PCA must predict exactly the held-out singles and each fold's reference controls.")
    shifts = lane_matched_pca_shifts(scored, include_predictions=True)
    halves = pd.concat([lane_matched_pca_shifts(scored.loc[scored["half"].eq(half)], include_predictions=False)
                        .assign(half=half) for half in ("A", "B")], ignore_index=True)
    half_values = halves.pivot(index=["target", "panel_id"], columns="half", values="measured_shift")
    if half_values.isna().any().any() or len(half_values) != len(shifts):
        raise ValueError("Every target and program must have a measured shift from each half.")
    metrics = []
    for panel in panels:
        group = shifts.loc[shifts["panel_id"].eq(panel)]
        split = half_values.xs(panel, level="panel_id")
        metrics.append({"panel_id": panel, "n_targets": len(group),
                        "shift_mae": group["absolute_error"].mean(),
                        "shift_rmse": np.sqrt(np.square(group["absolute_error"]).mean()),
                        "zero_shift_mae": group["measured_shift"].abs().mean(),
                        "shift_spearman": target_rank_correlation(group["measured_shift"], group["pca_shift"]),
                        "target_balanced_cell_rmse": np.sqrt(np.square(group["cell_rmse"]).mean()),
                        "median_within_target_spearman": group["within_target_spearman"].median(),
                        "n_defined_within_target": group["within_target_spearman"].notna().sum(),
                        "split_half_spearman": target_rank_correlation(split["A"], split["B"])})
    values = shifts.pivot(index="target", columns="panel_id", values=["measured_shift", "pca_shift"])
    split_values = half_values.unstack("panel_id")
    edges = []
    for left, right in combinations(panels, 2):
        measured = target_rank_correlation(values["measured_shift", left], values["measured_shift", right])
        predicted = target_rank_correlation(values["pca_shift", left], values["pca_shift", right])
        edges.append({"program_a": left, "program_b": right, "n_targets": len(values),
                      "measured_rho": measured, "pca_rho": predicted, "rho_difference": predicted - measured,
                      "half_a_rho": target_rank_correlation(split_values["A", left], split_values["A", right]),
                      "half_b_rho": target_rank_correlation(split_values["B", left], split_values["B", right])})
    return {"target_shifts": shifts, "program_metrics": pd.DataFrame(metrics),
            "program_relationships": pd.DataFrame(edges), "half_shifts": halves}
