import numpy as np
import pandas as pd


def relationship_errors(primary, dataset):
    """Compare predicted and measured hidden-program Spearman correlations across held-out pairs."""
    methods = ["ridge_singles", "ridge_measured", "ensemble_singles", "ensemble_measured"]
    records = []
    for side, block in primary.groupby("input_half", sort=True):
        programs = sorted(block.panel_id.unique())
        left, right = np.triu_indices(len(programs), k=1)
        addition = block.pivot(index="pair_id", columns="panel_id", values="addition").loc[:, programs]
        for view in ["rna_shift", "departure"]:
            reference = block.pivot(index="pair_id", columns="panel_id", values="observed").loc[:, programs]
            if view == "departure":
                reference = reference - addition
            truth = reference.corr(method="spearman").to_numpy()[left, right]
            for method in methods:
                values = block.pivot(index="pair_id", columns="panel_id", values=method).loc[:, programs]
                if view == "departure":
                    values = values - addition
                pred = values.corr(method="spearman").to_numpy()[left, right]
                defined = np.isfinite(pred) & np.isfinite(truth)
                records.append(dict(dataset=dataset, input_half=side, model=method, view=view,
                                    n_pairs=values.shape[0], n_endpoints=len(programs), n_edges=len(truth),
                                    n_defined=int(defined.sum()), correlation_mae=np.abs(pred[defined]-truth[defined]).mean(),
                                    sign_agreement=(np.sign(pred[defined]) == np.sign(truth[defined])).mean()))
    return pd.DataFrame(records)
