import numpy as np
import pandas as pd


def control_gene_qc(dataset, cells, genes, unique, counts, candidates, targets):
    """Audit pooled S-control detectability and retain the weakest lane for each candidate symbol."""
    control = cells.condition_role.eq("S_control")
    reference = cells.loc[control]
    qc = pd.DataFrame(index=pd.Index(sorted(candidates), name="gene"))
    qc["dataset"] = dataset
    qc["n_control_cells"] = len(reference)
    ids = genes.groupby("gene").feature_id.agg("|".join)
    qc["feature_ids"] = ids.reindex(qc.index).fillna("")
    qc["is_unique_endogenous"] = qc.index.isin(unique.gene)
    qc["is_screen_target"] = qc.index.isin(targets)
    lane_detection, lane_cpm = [], []
    for _, group in reference.groupby("gemgroup", sort=True):
        block = counts[group.index.to_numpy()]
        lane_detection.append(block.getnnz(axis=0) / len(group))
        lane_cpm.append(1e6 * np.asarray(block.sum(axis=0)).ravel() / group.library_umis.sum())
    block = counts[control.to_numpy()]
    values = {"control_detection_fraction": block.getnnz(axis=0) / len(reference),
              "control_cpm": 1e6 * np.asarray(block.sum(axis=0)).ravel() / reference.library_umis.sum(),
              "min_lane_detection_fraction": np.min(lane_detection, axis=0),
              "min_lane_cpm": np.min(lane_cpm, axis=0)}
    for name, value in values.items():
        qc[name] = pd.Series(value, index=unique.gene).reindex(qc.index)
    return qc.reset_index()
