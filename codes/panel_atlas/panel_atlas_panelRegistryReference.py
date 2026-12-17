import numpy as np
import pandas as pd

from .candidate_control_coverage import CANDIDATE_PROGRAMS
from .panel_registry_repeatability import panel_registry_repeatability


def panel_registry_reference(coverage: pd.DataFrame, shifts: np.ndarray, primary: set[str]) -> pd.DataFrame:
    """Compare candidate repeatability with 500 size- and abundance-matched sets per candidate."""
    rng = np.random.default_rng(4520)
    excluded = primary.union(*CANDIDATE_PROGRAMS.values())
    background = np.flatnonzero(~coverage.index.isin(excluded))
    abundance = np.log2(coverage.cpm.to_numpy())
    rows = []
    for program, genes in CANDIDATE_PROGRAMS.items():
        original = coverage.index.get_indexer(genes)
        if np.any(original < 0):
            raise ValueError(f"Missing eligible candidate marker for {program}.")
        nearest = []
        for pos in original:
            distances = np.abs(abundance[background] - abundance[pos])
            nearest.append(background[np.argsort(distances, kind="stable")[:50]])
        sampled = np.empty((500, len(genes)), dtype=int)
        for draw in sampled:
            for j, choices in enumerate(nearest):
                draw[j] = rng.choice(choices[~np.isin(choices, draw[:j])])
        scores = np.stack([shifts[:, :, group].mean(axis=2) for group in sampled], axis=2)
        random_rho = np.median(panel_registry_repeatability(scores), axis=0)
        observed = np.median(panel_registry_repeatability(shifts[:, :, original].mean(axis=2)))
        rows.append({
            "program": program, "genes": len(genes), "random_sets": len(sampled), "median_cell_half_rho": observed,
            "reference_median": np.median(random_rho), "reference_p05": np.quantile(random_rho, 0.05),
            "reference_p95": np.quantile(random_rho, 0.95), "reference_at_least_as_high": (random_rho >= observed).sum(),
            "median_abs_log2_cpm_gap": np.median(np.abs(abundance[sampled] - abundance[original])),
        })
    return pd.DataFrame(rows)
