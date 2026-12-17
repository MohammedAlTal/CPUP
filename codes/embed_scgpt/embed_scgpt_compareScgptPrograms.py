import numpy as np
import pandas as pd

from .summarize_pca_pilot import summarize_pca_pilot


def compare_scgpt_programs(
    cells: pd.DataFrame, scores: pd.DataFrame, cell_predictions: pd.DataFrame,
    pca_shifts: pd.DataFrame, pca_metrics: pd.DataFrame, pca_relationships: pd.DataFrame,
) -> dict[str, pd.DataFrame]:
    """Reuse the lane-matched RNA endpoint and join the two readouts only after checking their references."""
    computed = summarize_pca_pilot(cells, scores, cell_predictions)
    checks = [
        ("target_shifts", pca_shifts, ["target", "panel_id"], ["fold", "n_cells", "n_lanes", "measured_shift"]),
        ("program_metrics", pca_metrics, ["panel_id"], ["n_targets", "zero_shift_mae", "split_half_spearman"]),
        ("program_relationships", pca_relationships, ["program_a", "program_b"],
         ["n_targets", "measured_rho", "half_a_rho", "half_b_rho"]),
    ]
    for name, baseline, keys, reference in checks:
        matched = baseline[keys + reference].merge(
            computed[name][keys + reference], on=keys, how="outer", validate="one_to_one", indicator=True,
            suffixes=("_archive", "_replay"),
        )
        if (not matched["_merge"].eq("both").all() or not np.allclose(
            matched[[f"{column}_archive" for column in reference]], matched[[f"{column}_replay" for column in reference]],
            rtol=0, atol=1e-11, equal_nan=True,
        )):
            raise ValueError(f"The measured RNA reference in {name} differs from the frozen PCA pilot.")

    errors = ["absolute_error", "cell_rmse", "within_target_spearman"]
    shifts = pca_shifts.rename(columns={field: f"pca_{field}" for field in errors}).merge(
        computed["target_shifts"][["target", "panel_id", "pca_shift", *errors]].rename(
            columns={"pca_shift": "scgpt_shift", **{field: f"scgpt_{field}" for field in errors}}),
        on=["target", "panel_id"], validate="one_to_one",
    )
    metrics = pd.concat([pca_metrics.assign(model="pca"), computed["program_metrics"].assign(model="scgpt")],
                        ignore_index=True)
    edges = pca_relationships.rename(columns={"rho_difference": "pca_minus_rna"}).merge(
        computed["program_relationships"][["program_a", "program_b", "pca_rho", "rho_difference"]].rename(
            columns={"pca_rho": "scgpt_rho", "rho_difference": "scgpt_minus_rna"}),
        on=["program_a", "program_b"], validate="one_to_one",
    )
    edges = edges[["program_a", "program_b", "n_targets", "measured_rho", "pca_rho", "scgpt_rho",
                   "pca_minus_rna", "scgpt_minus_rna", "half_a_rho", "half_b_rho"]]
    return {"target_shifts": shifts, "program_metrics": metrics, "program_relationships": edges}
