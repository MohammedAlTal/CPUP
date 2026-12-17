import json
from pathlib import Path

import numpy as np
import pandas as pd

from .lane_matched_gene_shifts import lane_matched_gene_shifts
from .marker_omission_tables import marker_omission_tables
from .panel_response_table import panel_response_table
from .split_response_repeatability import split_response_repeatability


def measure_single_responses(counts_path: Path, panel_path: Path) -> dict[str, pd.DataFrame]:
    """Measure single-target and marker shifts, sampling repeatability and four-marker omission sensitivity."""
    definition = json.loads(Path(panel_path).read_text(encoding="utf-8"))
    panels = definition["panels"]
    scored = [panel for panel in panels if panel["role"] in {"primary", "exploratory"}]
    markers = list(dict.fromkeys(marker for panel in panels for marker in panel["markers"]))
    metadata = ["barcode", "gemgroup", "condition_role", "single_target", "construct", "library_umis"]
    cells = pd.read_csv(counts_path, usecols=[*metadata, *markers], keep_default_na=False)
    if set(cells["condition_role"]) != {"single", "S_control"} or not cells["barcode"].is_unique:
        raise ValueError("Expected two roles, single and S_control, with one row per barcode.")
    single = cells["condition_role"].eq("single")
    if not cells["single_target"].ne("").equals(single) or cells["construct"].eq("").any():
        raise ValueError("Target names and control constructs do not match the condition roles.")
    if cells["barcode"].eq("").any() or cells["gemgroup"].eq("").any():
        raise ValueError("Missing barcode or technical lane.")
    counts = cells[["library_umis", *markers]]
    if not all(pd.api.types.is_integer_dtype(column) for column in counts.dtypes):
        raise ValueError("Marker and library counts must be integers.")
    if cells["library_umis"].le(0).any() or counts.lt(0).any().any():
        raise ValueError("Cells require positive library sizes and nonnegative marker counts.")
    if cells[markers].sum(axis=1).gt(cells["library_umis"]).any():
        raise ValueError("Marker counts exceed the whole-transcriptome library size.")
    for panel in panels:
        members = panel["markers"]
        if not members or len(set(members)) != len(members):
            raise ValueError(f"Invalid markers in panel {panel['id']}")
        expected = "individual_markers" if panel["role"] == "descriptive" else "equal_positive_mean"
        if panel["role"] not in {"primary", "exploratory", "descriptive"} or panel["aggregation"] != expected:
            raise ValueError(f"Unsupported role or scoring rule in panel {panel['id']}")
    cells["condition"] = np.where(single, cells["single_target"], cells["construct"])
    lane_qc = cells.groupby(["gemgroup", "condition_role", "condition"]).agg(
        n_cells=("barcode", "size"), library_umis=("library_umis", "sum"),
    ).reset_index()
    shifts, treated_cpm, reference_cpm, sampling = lane_matched_gene_shifts(cells, markers)
    responses = panel_response_table(shifts, sampling, scored)
    marker_tables = []
    for panel in panels:
        for marker in panel["markers"]:
            marker_tables.append(pd.DataFrame({
                "panel_id": panel["id"], "role": panel["role"], "marker": marker,
                "treated_cpm": treated_cpm[marker], "control_cpm": reference_cpm[marker],
                "log2_shift": shifts[marker],
            }).reset_index())
    half_scores, by_seed, repeatability = split_response_repeatability(cells, scored)
    omissions, omission_summary = marker_omission_tables(shifts, scored)
    return {
        "responses": responses, "marker_effects": pd.concat(marker_tables, ignore_index=True),
        "half_scores": half_scores, "repeatability_by_seed": by_seed, "repeatability": repeatability,
        "marker_omissions": omissions, "omission_summary": omission_summary, "lane_qc": lane_qc,
    }
