import numpy as np

from .development_ridge_path import development_ridge_path
from .ensemble_display import PRIMARY_PROGRAMS
from .graph_neighbors import graph_neighbors


CANDIDATES = ("candidate_1", "candidate_2", "candidate_3")
GRAPH_PATHS = ("own", "all", *CANDIDATES, "graph", "weighted", "uniform")


def graph_fold_paths(features, residual, measured, draws, training, evaluation, programs=PRIMARY_PROGRAMS):
    """Relearn four neighborhoods and return each ridge path on the current training subset."""
    if np.any(training & evaluation) or not evaluation.any() or not training.any():
        raise ValueError("Training and validation sets must be disjoint and nonempty.")
    rho, best, votes = graph_neighbors(measured[training], draws[:, training])
    output, records = [], []
    for j, panel in enumerate(programs):
        others = [k for k in range(4) if k != j]
        designs = [[j], list(range(4)), *[[j, k] for k in others]]
        paths = []
        for cols in designs:
            x = features[:, cols, :].reshape(len(measured), -1)
            paths.append(development_ridge_path(x, residual[:, j:j+1], training, x[evaluation])[:, :, 0])
        candidates = np.stack(paths[2:], axis=-1)
        paths.extend([candidates[:, :, others.index(best[j])], candidates @ votes[j, others],
                      candidates.mean(axis=-1)])
        output.append(np.stack(paths, axis=2))
        for index, k in enumerate(others):
            records.append({"panel_id": panel, "candidate": CANDIDATES[index], "neighbor": programs[k],
                            "training_pairs": int(training.sum()), "rho": rho[j, k],
                            "selected": best[j] == k, "vote_share": votes[j, k]})
    return np.stack(output, axis=2), records
