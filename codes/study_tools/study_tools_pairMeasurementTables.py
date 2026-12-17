import numpy as np
import pandas as pd


def pair_measurement_tables(
    lanes: pd.DataFrame, pairs: pd.DataFrame, panels: list[dict], partition: str,
) -> dict[str, pd.DataFrame]:
    """Convert partition-specific lane totals to marker effects and program responses for every gene pair."""
    reference_roles = {"development": "D_control", "test": "T_control"}
    if partition not in reference_roles or set(lanes["condition_role"]) != {partition, reference_roles[partition]}:
        raise ValueError("Lane rows must contain exactly the requested partition and its assigned reference.")
    keys = ["target_a", "target_b"]
    markers = [marker for panel in panels for marker in panel["markers"]]
    treated = lanes.loc[lanes["condition_role"].eq(partition)]
    reference = lanes.loc[lanes["condition_role"].eq(reference_roles[partition])].set_index("gemgroup", verify_integrity=True)
    if (lanes["library_umis"] <= 0).any() or (lanes["n_cells"] <= 0).any():
        raise ValueError("Each observed lane must have positive cells and whole-transcriptome library counts.")
    totals = treated.groupby(keys, sort=True)[["n_cells", "library_umis", *markers]].sum()
    libraries = treated.pivot(index=keys, columns="gemgroup", values="library_umis").fillna(0)
    weights = libraries.div(totals["library_umis"], axis="index")
    if not weights.columns.isin(reference.index).all() or not np.allclose(weights.sum(axis=1), 1):
        raise ValueError("Every contributing lane needs its assigned reference and each pair's weights must sum to one.")
    treated_cpm = totals[markers].div(totals["library_umis"], axis="index") * 1_000_000
    lane_cpm = reference[markers].div(reference["library_umis"], axis="index") * 1_000_000
    control_cpm = weights.dot(lane_cpm.loc[weights.columns])
    shifts = np.log2(treated_cpm + 0.05) - np.log2(control_cpm + 0.05)
    pair_info = pairs.set_index(keys, verify_integrity=True).sort_index()
    if not totals.index.equals(pair_info.index) or not totals["n_cells"].equals(pair_info["n_cells"]):
        raise ValueError(f"Measured pair keys or cell counts differ from frozen {partition} assignments.")
    fold = {"development_fold": pair_info["development_fold"]} if partition == "development" else {}
    label_rows = []
    marker_rows = []
    for panel in panels:
        members = panel["markers"]
        label_rows.append(totals[["n_cells", "library_umis"]].assign(
            **fold, panel_id=panel["id"], n_markers=len(members), observed_shift=shifts[members].mean(axis=1),
        ).reset_index())
        for marker in members:
            marker_rows.append(pd.DataFrame({
                **fold, "panel_id": panel["id"], "marker": marker, "marker_umis": totals[marker],
                "treated_cpm": treated_cpm[marker], "control_cpm": control_cpm[marker], "log2_shift": shifts[marker],
            }).reset_index())
    labels = pd.concat(label_rows, ignore_index=True)
    return {
        f"{partition}_labels": labels[[*keys, *fold, "panel_id", "n_markers", "n_cells", "library_umis", "observed_shift"]],
        f"{partition}_marker_effects": pd.concat(marker_rows, ignore_index=True),
        f"{partition}_lane_counts": lanes,
    }
