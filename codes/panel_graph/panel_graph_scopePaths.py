import numpy as np

from ..cross_panel_graph_edges import graph_bank, graph_diagnostics, signed_laplacian
from .slopes_path import slopes_path


def scope_paths(folds, omit, residual, eligible, seeds, strengths, features, truth, hidden):
    """Build graphs on the current training rows and fit both assay orientations along all regularization paths."""
    train = ~np.isin(folds, omit)
    bank = graph_bank(residual[:, train], eligible, seeds)
    graphs = ["real", *(f"rewire_{i:02d}" for i in range(1, len(seeds)+1))]
    omitted = ",".join(str(v) for v in omit)
    diagnostics = [dict(omitted_folds=omitted, n_train=int(train.sum()), graph=graphs[i],
                        seed=int(seed), **graph_diagnostics(bank[0], bank[i]))
                   for i, seed in enumerate(seeds, start=1)]
    edges = []
    if len(omit) == 1:
        for name, adj in zip(graphs, bank):
            a, b = np.triu(adj, k=1).nonzero()
            edges.extend(dict(outer_fold=omit[0], graph=name, source=hidden[j], target=hidden[k],
                              weight=adj[j, k]) for j, k in zip(a, b))
    L = np.stack([signed_laplacian(adj) for adj in bank])
    fits = []
    for x, y in zip(features, truth):
        fits.append(slopes_path(x[0, train], y[train]-x[0, train, :, 0], L, strengths))
    return fits, diagnostics, edges
