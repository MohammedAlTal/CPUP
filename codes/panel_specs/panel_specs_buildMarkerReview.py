import numpy as np
import pandas as pd


def build_marker_review(
    candidates: pd.DataFrame,
    features: pd.DataFrame,
    cells: pd.DataFrame,
    library_totals: np.ndarray,
    marker_counts: pd.DataFrame,
    control_pools: pd.Series,
) -> pd.DataFrame:
    """Count marker UMIs and positive cells in S, then apply the three marker rules."""
    if not (cells.index.equals(control_pools.index) and cells.index.equals(marker_counts.index)):
        raise ValueError("Cell, pool and expression indices must match in matrix-column order")
    libraries = np.asarray(library_totals)
    if libraries.shape != (len(cells),):
        raise ValueError("Expected one full-transcriptome library size per barcode")
    s_mask = control_pools.eq("S")
    s_cells = int(s_mask.sum())
    s_libraries = libraries[s_mask.to_numpy()]
    if s_cells == 0 or np.any(s_libraries <= 0):
        raise ValueError("S must contain positive-library control cells")
    s_umis = int(s_libraries.sum(dtype=np.int64))
    s_counts = marker_counts.loc[s_mask]
    gene_totals = s_counts.sum(axis=0)
    detected_counts = s_counts.gt(0).sum(axis=0)

    targets = cells.loc[cells["guide_pass"], ["target_a", "target_b"]]
    direct_targets = set(targets["target_a"].dropna()) | set(targets["target_b"].dropna())
    matching_features = features.loc[features["symbol"].isin(candidates["marker"])]
    identifiers = matching_features.groupby("symbol", sort=False)["ensembl_id"].agg(list)

    records = []
    for candidate in candidates.itertuples(index=False):
        marker = candidate.marker
        feature_ids = identifiers.get(marker, [])
        direct_target = marker in direct_targets
        reasons = []
        if direct_target:
            reasons.append("screen target")
        total = detected = cpm = percent = cpm_pass = detection_pass = pd.NA
        if len(feature_ids) == 1:
            total = int(gene_totals[marker])
            detected = int(detected_counts[marker])
            cpm = 1_000_000 * total / s_umis
            percent = 100 * detected / s_cells
            cpm_pass = 1_000_000 * total >= s_umis
            detection_pass = 100 * detected >= 5 * s_cells
            if not cpm_pass:
                reasons.append("CPM <1")
            if not detection_pass:
                reasons.append("detection <5%")
        else:
            reasons.append("missing feature" if not feature_ids else "ambiguous feature")

        records.append({
            "program_id": candidate.program_id, "program_name": candidate.program_name,
            "marker": marker, "matched_geo_symbol": marker if feature_ids else "",
            "ensembl_ids": ";".join(feature_ids), "matched_feature_rows": len(feature_ids),
            "direct_screen_target": direct_target, "s_cells": s_cells, "s_library_umis": s_umis,
            "marker_umis": total, "detected_cells": detected, "detection_percent": percent,
            "pooled_cpm": cpm, "passes_cpm": cpm_pass, "passes_detection": detection_pass,
            "eligible": not reasons, "exclusion_reasons": " and ".join(reasons),
        })
    result = pd.DataFrame.from_records(records)
    return result.astype({"marker_umis": "Int64", "detected_cells": "Int64",
                          "passes_cpm": "boolean", "passes_detection": "boolean",
                          "detection_percent": "Float64", "pooled_cpm": "Float64"})
