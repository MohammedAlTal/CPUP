from pathlib import Path

import numpy as np
import pandas as pd

from .candidate_control_coverage import CANDIDATE_PROGRAMS
from .panel_registry_repeatability import panel_registry_repeatability
from .v1_release_files import PRIMARY


def panel_registry_screen(
    root: Path, registry: pd.DataFrame, coverage: pd.DataFrame, targets: pd.Index, shifts: np.ndarray,
) -> tuple[pd.DataFrame, dict]:
    """Screen every Norman marker list on singles and check that primary responses match the original tables."""
    listed = registry.loc[registry.dataset.eq("norman"), ["family", "program", "genes"]].copy()
    candidates = pd.DataFrame([("proposed", name, ";".join(genes)) for name, genes in CANDIDATE_PROGRAMS.items()],
                              columns=listed.columns)
    panels = pd.concat([listed, candidates], ignore_index=True).set_index("program", verify_integrity=True)
    rows = []
    scores = {}
    for name, panel in panels.iterrows():
        genes = panel.genes.split(";")
        positions = coverage.index.get_indexer(genes)
        kept = positions[positions >= 0]
        row = {"program": name, "family": panel.family, "supplied_genes": len(genes), "eligible_genes": len(kept)}
        rows.append(row)
        if len(kept) < 4:
            continue
        full = shifts[:, :, kept].mean(axis=2)
        scores[name] = full
        reliability = panel_registry_repeatability(full)
        reduced = (len(kept) * full[0, :, None] - shifts[0][:, kept]) / (len(kept) - 1)
        rank_full = pd.Series(full[0]).rank()
        omission = pd.DataFrame(reduced).rank().corrwith(rank_full)
        row.update({
            "min_detection_percent": coverage.detection_percent.iloc[kept].min(),
            "min_cpm": coverage.cpm.iloc[kept].min(),
            "median_cell_half_rho": np.median(reliability), "min_cell_half_rho": reliability.min(),
            "max_cell_half_rho": reliability.max(), "min_omission_rho": omission.min(),
            "max_reversals_per_omission": (reduced * full[0, :, None] < 0).sum(axis=0).max(),
        })
    table = pd.DataFrame(rows).set_index("program")
    whole = pd.DataFrame({name: values[0] for name, values in scores.items()}, index=targets)
    corr = whole.rank().corr()
    for primary in PRIMARY:
        table["rho_vs_" + primary] = corr[primary]
        table.loc[primary, "rho_vs_" + primary] = np.nan
    nearest = corr.abs().mask(np.eye(len(corr), dtype=bool)).idxmax()
    table["nearest_program"] = nearest
    table["rho_vs_nearest"] = pd.Series({name: corr.at[name, other] for name, other in nearest.items()})

    # Check all targets, every seed and both directions against the published v1 outputs.
    directory = root / "results/single_responses"
    original = pd.read_csv(directory / "responses.csv").pivot(index="target", columns="panel_id", values="score")
    halves = pd.read_csv(directory / "half-scores.csv").set_index(["panel_id", "seed", "target"])
    reference_index = pd.MultiIndex.from_product([PRIMARY, range(4500, 4510), targets])
    expected = halves.loc[reference_index, ["score_a", "score_b"]].to_numpy().reshape(len(PRIMARY), 10, len(targets), 2)
    actual = np.stack([scores[name][1:] for name in PRIMARY]).reshape(len(PRIMARY), 10, 2, len(targets))
    whole_diff = (original.loc[targets, list(PRIMARY)] - whole[list(PRIMARY)]).abs().to_numpy()
    half_diff = np.abs(expected - actual.transpose(0, 1, 3, 2))
    if not (whole_diff.max() < 1e-12 and half_diff.max() < 1e-12):
        raise ValueError("Original four program scores or split assignments failed reproduction.")
    checks = {"whole_scores": whole_diff.size, "max_whole_difference": float(whole_diff.max()),
              "half_scores": half_diff.size, "max_half_difference": float(half_diff.max())}
    return table.reset_index(), checks
