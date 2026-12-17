import numpy as np
import pandas as pd


def masking_summary(metrics, relationships):
    """Average four program scores and six absolute RNA correlation gaps within each mask first."""
    records = []
    for model in ("pca", "scgpt"):
        for mask in ("unmasked", "markers", "random_01", "random_02", "random_03"):
            scores = metrics.loc[metrics.model.eq(model) & metrics["mask"].eq(mask)]
            edges = relationships.loc[relationships.model.eq(model) & relationships["mask"].eq(mask)]
            if (len(scores) != 4 or len(edges) != 6 or scores.panel_id.nunique() != 4
                    or edges.duplicated(["program_a", "program_b"]).any()
                    or not scores.n_targets.eq(105).all() or not edges.n_targets.eq(105).all()
                    or not np.isfinite(scores[["shift_spearman", "shift_mae"]]).all().all()
                    or not np.isfinite(edges[["predicted_rho", "measured_rho"]]).all().all()):
                raise ValueError("Each readout must have four complete programs and six relationships.")
            records.append({"model": model, "mask": mask, "mean_shift_rho": scores.shift_spearman.mean(),
                            "mean_shift_mae": scores.shift_mae.mean(),
                            "mean_absolute_edge_gap": (edges.predicted_rho - edges.measured_rho).abs().mean()})
        averages = pd.DataFrame(records[-3:]).mean(numeric_only=True).to_dict()
        records.append({"model": model, "mask": "random_mean", **averages})
    return pd.DataFrame(records)
