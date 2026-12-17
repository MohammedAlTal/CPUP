import numpy as np
import pandas as pd


def graph_relationships(data, reference):
    """Score predicted Spearman correlations on all 435 hidden-program pairs and both disjoint-cell orientations."""
    entries = []
    pairs = np.triu_indices(30, k=1)
    ref = reference.reset_index()
    for side, rows in data.groupby("input_half"):
        truth_rows = ref.loc[ref.input_half.eq(side)]
        observed = truth_rows.pivot(index="pair_id", columns="panel_id", values="observed")
        addition = truth_rows.pivot(index="pair_id", columns="panel_id", values="addition")
        for view in ["rna_shift", "departure"]:
            truth = observed if view == "rna_shift" else observed - addition
            target = truth.corr(method="spearman").to_numpy()[pairs]
            for graph, block in rows.groupby("graph"):
                for model in ["ridge", "ensemble"]:
                    estimates = block.pivot(index="pair_id", columns="panel_id", values=model)
                    estimates = estimates.loc[truth.index, truth.columns]
                    if view == "departure":
                        estimates = estimates - addition
                    assoc = estimates.corr(method="spearman").to_numpy()[pairs]
                    valid = np.isfinite(assoc) & np.isfinite(target)
                    entries.append(dict(graph=graph, model=model, input_half=side, view=view,
                                        n_defined=int(valid.sum()), correlation_mae=np.abs(assoc[valid]-target[valid]).mean(),
                                        sign_agreement=np.mean(np.sign(assoc[valid]) == np.sign(target[valid]))))
    return pd.DataFrame(entries)
