import numpy as np
import pandas as pd


def graph_consensus(edges, markers):
    """Check outer signed-degree, weight and marker constraints, then count occurrences of each real link."""
    edges = edges.copy()
    nodes = set(markers.loc[markers.panel_role.eq("hidden"), "program_id"])
    marker_sets = markers.loc[markers.retained].groupby("program_id").stable_gene_id.agg(set)
    edges[["source", "target"]] = np.sort(edges[["source", "target"]].to_numpy(), axis=1)
    if not set(edges.source).union(edges.target).issubset(nodes) or edges.source.eq(edges.target).any():
        raise ValueError("The graph must use distinct hidden endpoints.")
    if edges.duplicated(["outer_fold", "graph", "source", "target"]).any():
        raise ValueError("Repeated edge within an outer fit.")
    for source, target in edges[["source", "target"]].drop_duplicates().itertuples(index=False):
        if marker_sets[source] & marker_sets[target]:
            raise ValueError("A graph edge connects two programs with shared marker IDs.")
    edges["sign"] = np.sign(edges.weight).astype(int)
    if edges.sign.eq(0).any() or not np.isfinite(edges.weight).all():
        raise ValueError("Only finite, nonzero edge weights are allowed.")
    pair_key = ["source", "target", "sign"]
    checks = []
    for fold, table in edges.groupby("outer_fold"):
        real = table.loc[table.graph.eq("real")]
        if len(table.graph.unique()) != 21 or real.empty:
            raise ValueError("Expected one real graph and twenty nonempty null graphs per fold.")
        real_set = set(real[pair_key].itertuples(index=False, name=None))
        degree = pd.concat([real[["source", "sign"]].set_axis(["node", "sign"], axis=1),
                            real[["target", "sign"]].set_axis(["node", "sign"], axis=1)]).value_counts().sort_index()
        for graph, sample in table.groupby("graph"):
            endpoints = pd.concat([sample[["source", "sign"]].set_axis(["node", "sign"], axis=1),
                                   sample[["target", "sign"]].set_axis(["node", "sign"], axis=1)])
            pd.testing.assert_series_equal(endpoints.value_counts().sort_index(), degree)
            np.testing.assert_allclose(np.sort(sample.weight), np.sort(real.weight), rtol=1e-10, atol=1e-12)
            sample_set = set(sample[pair_key].itertuples(index=False, name=None))
            checks.append(dict(dataset=sample.dataset.iloc[0], outer_fold=fold, graph=graph,
                               n_edges=len(sample), fraction_replaced=1-len(sample_set & real_set)/len(real_set)))
    real_edges = edges.loc[edges.graph.eq("real")].assign(abs_weight=lambda row: row.weight.abs())
    consensus = real_edges.groupby(["dataset", *pair_key], as_index=False).agg(
        n_folds=("outer_fold", "nunique"), mean_abs_weight=("abs_weight", "mean"))
    return consensus, pd.DataFrame(checks)
