import pandas as pd

from .lane_matched_gene_shifts import lane_matched_gene_shifts
from .panel_response_table import panel_response_table
from .response_half_mask import response_half_mask
from .target_rank_correlation import target_rank_correlation


def split_response_repeatability(
    cells: pd.DataFrame, panels: list[dict],
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Split cells and controls within strata for ten seeds and correlate the two rankings across targets."""
    cells = cells.sort_values("barcode").reset_index(drop=True)
    blocks = cells.groupby(["condition_role", "condition", "gemgroup"], sort=True).indices.values()
    markers = list(dict.fromkeys(marker for panel in panels for marker in panel["markers"]))
    split_tables = []
    correlations = []
    keys = ["target", "panel_id", "role"]
    for seed in range(4500, 4510):
        half_a = response_half_mask(len(cells), blocks, seed)
        halves = []
        for mask in (half_a, ~half_a):
            shifts, _, _, sampling = lane_matched_gene_shifts(cells.loc[mask], markers)
            scores = panel_response_table(shifts, sampling, panels)
            halves.append(scores[keys + ["n_cells", "score"]])
        paired = halves[0].merge(halves[1], how="outer", on=keys, suffixes=("_a", "_b"), validate="one_to_one")
        paired.insert(0, "seed", seed)
        count_columns = ["n_cells_a", "n_cells_b"]
        paired[count_columns] = paired[count_columns].fillna(0).astype("int64")
        split_tables.append(paired[["seed", *keys, *count_columns, "score_a", "score_b"]])
        for (panel_id, role), group in paired.groupby(["panel_id", "role"], sort=False):
            complete = group.dropna(subset=["score_a", "score_b"])
            correlations.append({
                "seed": seed, "panel_id": panel_id, "role": role, "n_targets": len(complete),
                "spearman": target_rank_correlation(complete["score_a"], complete["score_b"]),
            })
    by_seed = pd.DataFrame(correlations)
    summary = by_seed.groupby(["panel_id", "role"], sort=False).agg(
        n_targets=("n_targets", "min"), n_splits=("seed", "size"), n_defined=("spearman", "count"),
        median_spearman=("spearman", "median"), min_spearman=("spearman", "min"), max_spearman=("spearman", "max"),
    ).reset_index()
    summary.insert(4, "n_undefined", summary["n_splits"] - summary.pop("n_defined"))
    return pd.concat(split_tables, ignore_index=True), by_seed, summary
