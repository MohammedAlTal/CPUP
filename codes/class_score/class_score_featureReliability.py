import numpy as np
import pandas as pd


def feature_reliability(root, datasets):
    """Summarize disjoint parent-cell agreement of the actual masked family inputs and training PCA variance."""
    rows = []
    for dataset in datasets:
        with np.load(root / "results/family_inputs" / (dataset + ".npz"), allow_pickle=False) as arrays:
            halves = np.asarray(arrays["half_masked"], dtype=float)
            families = arrays["masked_families"]
        panel_rhos = []
        for half_a, half_b in halves:
            a = pd.DataFrame(half_a).rank().to_numpy()
            b = pd.DataFrame(half_b).rank().to_numpy()
            a -= a.mean(axis=0)
            b -= b.mean(axis=0)
            scale = np.sqrt(np.sum(a*a, axis=0)*np.sum(b*b, axis=0))
            corr = np.divide(np.sum(a*b, axis=0), scale, out=np.full(len(scale), np.nan), where=scale > 0)
            panel_rhos.append(corr)
        medians = pd.DataFrame(panel_rhos).median(axis=0)
        with np.load(root / "results/family_models" / f"{dataset}-training-projections.npz", allow_pickle=False) as projections:
            for family in np.unique(families):
                values = medians[families == family].dropna()
                variance = [projections[f"{family}__omit_{fold}__explained_fraction"].sum() for fold in range(1, 6)]
                rows.append(dict(dataset=dataset, family=family, masked_panels=len(medians[families == family]),
                                 finite_parent_reliability=len(values), median_parent_half_spearman=values.median(),
                                 q25_parent_half_spearman=values.quantile(.25), q75_parent_half_spearman=values.quantile(.75),
                                 mean_parent_variance_first_three_pcs=np.mean(variance),
                                 min_parent_variance_first_three_pcs=min(variance),
                                 max_parent_variance_first_three_pcs=max(variance)))
    return pd.DataFrame(rows)
