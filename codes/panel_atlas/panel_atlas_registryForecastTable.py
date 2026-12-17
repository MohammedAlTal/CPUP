import numpy as np
import pandas as pd

from .ensemble_display import PRIMARY_PROGRAMS
from .registry_forecast_errors import registry_forecast_errors


def registry_forecast_table(panels, screened, original, pairs, targets, shifts, doubles):
    """Compute each panel's errors and audit every signed outcome and prediction against the primary run."""
    folds = pairs.development_fold.to_numpy(dtype=int)
    parent_a, parent_b = targets.get_indexer(pairs.target_a), targets.get_indexer(pairs.target_b)
    if min(parent_a.min(), parent_b.min()) < 0:
        raise ValueError("Missing single response for a development parent.")
    records, checks = [], []
    for panel in panels.itertuples():
        positions = doubles.columns.get_indexer(panel.genes.split(";"))
        keep = positions[positions >= 0]
        if len(keep) != screened.loc[panel.program, "eligible_genes"]:
            raise ValueError(f"Eligibility changed for {panel.program}.")
        if len(keep) < 4:
            continue
        scores = shifts[:, :, keep].mean(axis=2)
        observed = doubles.iloc[:, keep].mean(axis=1).to_numpy()
        scale, losses = registry_forecast_errors(scores, observed, parent_a, parent_b, folds)
        if panel.program in PRIMARY_PROGRAMS:
            ref = original.loc[original.panel_id.eq(panel.program)]
            checks.append(np.abs(observed - ref.observed_shift.to_numpy()).max())
            for model, values in losses.items():
                baseline = (ref[model] - ref.observed_shift).abs() / ref.scale
                checks.append(np.abs(baseline.to_numpy() - values).max())
        delta = losses["same"] - losses["opposite"]
        records.append({"family": panel.family, "program": panel.program, "eligible_genes": len(keep),
                        "scale": scale, **{name: values.mean() for name, values in losses.items()},
                        "same_minus_opposite": delta.mean(), "pairs_favoring_same": (delta < 0).sum()})
    if len(checks) != 20 or not np.all(np.array(checks) < 1e-10):
        raise ValueError("The original four outcomes or held-out errors failed reproduction.")
    table = pd.DataFrame(records)
    summary = table.groupby("family").agg(
        programs=("program", "size"), median_addition=("addition", "median"), median_ridge=("ridge", "median"),
        median_same=("same", "median"), median_opposite=("opposite", "median"),
        median_difference=("same_minus_opposite", "median"),
        same_lower=("same_minus_opposite", lambda x: (x < 0).sum()),
        opposite_lower=("same_minus_opposite", lambda x: (x > 0).sum()),
    ).reset_index()
    return table, summary, float(max(checks))
