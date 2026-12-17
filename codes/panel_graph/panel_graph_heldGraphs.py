import numpy as np
import pandas as pd

from .inner_ensemble import inner_ensemble


def held_graphs(dataset, outer, folds, pair_ids, hidden, scale, features, truth, cache, chosen, strengths, graphs):
    """Publish independent held predictions and fitted ensemble weights at the outer-training choice for each graph."""
    held = folds == outer
    frames, weights = [], []
    records = [("none", 0, 0), *[(name, j, chosen[j]) for j, name in enumerate(graphs)]]
    for side, (x, y) in enumerate(zip(features, truth)):
        center, divisor, intercept, slopes = cache[(outer,)][side]
        template = pd.DataFrame(dict(dataset=dataset, pair_id=np.repeat(pair_ids[held], len(hidden)),
                                     development_fold=outer, input_half="AB"[side], truth_half="BA"[side],
                                     panel_id=np.tile(hidden, held.sum()), scale=np.tile(scale, held.sum()),
                                     observed=(y[held]*scale).ravel()))
        design = (x[0, held]-center)/divisor
        addition = x[0, held, :, 0]
        for name, graph, strength in records:
            beta = slopes[graph, strength]
            q = intercept + np.einsum("npd,pd->np", design, beta)
            w = inner_ensemble(outer, folds, side, x, y, cache, graph, strength)
            frames.append(template.assign(graph=name, ridge=((addition+q)*scale).ravel(),
                                          ensemble=((addition+q*w)*scale).ravel()))
            weights.append(pd.DataFrame(dict(dataset=dataset, outer_fold=outer, input_half="AB"[side],
                           graph=name, strength=strengths[strength], panel_id=hidden, ensemble_weight=w,
                           beta_glycolysis=beta[:, -2], beta_g1s=beta[:, -1])))
    return frames, weights
