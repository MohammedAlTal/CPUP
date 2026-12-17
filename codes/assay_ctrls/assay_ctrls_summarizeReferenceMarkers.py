import numpy as np
import pandas as pd


def summarize_reference_markers(
    features: pd.DataFrame,
    cells: pd.DataFrame,
    library_totals: np.ndarray,
    marker_counts: pd.DataFrame,
    control_pools: pd.Series,
) -> pd.DataFrame:
    """Measure marker abundance and detection in the S controls pooled and within each lane."""
    reference = control_pools.eq("S")
    if not reference.any():
        raise ValueError("No eligible S controls were found.")
    reference_counts = marker_counts.loc[reference]
    lanes = cells.loc[reference, "gemgroup"]
    libraries = pd.Series(library_totals, index=cells.index).loc[reference]
    if libraries.le(0).any() or lanes.isna().any():
        raise ValueError("Every S control needs a positive library and a known lane.")

    n_s = len(reference_counts)
    total_s_umis = int(libraries.sum())
    marker_umis = reference_counts.sum()
    detected = reference_counts.gt(0).sum()
    lane_umis = reference_counts.groupby(lanes, sort=True).sum()
    lane_positive = reference_counts.gt(0).groupby(lanes, sort=True).sum()
    lane_n = lanes.value_counts().reindex(lane_umis.index)
    lane_libraries = libraries.groupby(lanes, sort=True).sum()
    lane_cpm = lane_umis.mul(1_000_000).div(lane_libraries, axis="index")
    lane_percent = lane_positive.mul(100).div(lane_n, axis="index")
    lanes_passing = lane_umis.mul(1_000_000).ge(lane_libraries, axis="index") & (
        lane_positive.mul(100).ge(5 * lane_n, axis="index")
    )

    qualified_guides = cells.loc[cells["guide_pass"], ["target_a", "target_b"]]
    targeted = set(qualified_guides["target_a"].dropna()) | set(qualified_guides["target_b"].dropna())
    guide_aliases = {"C3orf72": "FOXL2NB", "C19orf26": "CBARP", "KIAA1804": "RP5-862P8.2",
                     "RHOXF2": "RHOXF2B"}
    targeted.update(alias for guide, alias in guide_aliases.items() if guide in targeted)
    matches = features.loc[features["symbol"].isin(marker_counts.columns)].set_index("symbol")
    if not matches.index.is_unique or set(matches.index) != set(marker_counts.columns):
        raise ValueError("Each counted marker must match one unique feature.")
    evidence = pd.DataFrame(index=marker_counts.columns)
    evidence.index.name = "marker"
    evidence["ensembl_id"] = matches["ensembl_id"]
    evidence["n_s"] = n_s
    evidence["total_s_library_umis"] = total_s_umis
    evidence["detected"] = detected
    evidence["detection_percent"] = 100 * detected / n_s
    evidence["marker_umis"] = marker_umis
    evidence["pooled_cpm"] = 1_000_000 * marker_umis / total_s_umis
    evidence["direct_screen_target"] = evidence.index.isin(targeted)
    evidence["unique_feature"] = True
    evidence["eligible"] = (
        ~evidence["direct_screen_target"] & (100 * detected >= 5 * n_s)
        & (1_000_000 * marker_umis >= total_s_umis)
    )
    evidence["min_lane_detection_percent"] = lane_percent.min()
    evidence["max_lane_detection_percent"] = lane_percent.max()
    evidence["min_lane_cpm"] = lane_cpm.min()
    evidence["max_lane_cpm"] = lane_cpm.max()
    evidence["lanes_passing"] = lanes_passing.sum()
    evidence["lanes_total"] = len(lane_cpm)
    return evidence.reset_index()
