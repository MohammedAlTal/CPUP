import numpy as np
import pandas as pd

from .panel_registry_repeatability import panel_registry_repeatability


def wessels_single_screen(
    programs: pd.DataFrame, coverage: pd.DataFrame, shifts: np.ndarray, paired: np.ndarray,
) -> pd.DataFrame:
    """Compare cell-half target rankings for each supplied panel and for pair parents alone."""
    rows = []
    for panel in programs.itertuples():
        genes = panel.genes.split(";")
        if len(set(genes)) != panel.n_genes or len(genes) != panel.n_genes:
            raise ValueError(f"Check the number of unique markers in {panel.program}.")
        positions = coverage.index.get_indexer(genes)
        keep = positions[positions >= 0]
        row = {"family": panel.family, "program": panel.program, "supplied_genes": len(genes),
               "eligible_genes": len(keep), "scored": len(keep) >= 4}
        rows.append(row)
        if not row["scored"]:
            continue
        scores = shifts[:, :, keep].mean(axis=2)
        repeat = panel_registry_repeatability(scores)
        parents = panel_registry_repeatability(scores[:, paired])
        row.update({
            "min_detection_percent": coverage.detection_percent.iloc[keep].min(),
            "min_cpm": coverage.cpm.iloc[keep].min(),
            "median_absolute_shift": np.median(np.abs(scores[0])),
            "median_cell_half_rho": np.median(repeat),
            "min_cell_half_rho": repeat.min(),
            "max_cell_half_rho": repeat.max(),
            "median_parent_only_rho": np.median(parents),
            "min_parent_only_rho": parents.min(),
            "max_parent_only_rho": parents.max(),
        })
    return pd.DataFrame(rows)
