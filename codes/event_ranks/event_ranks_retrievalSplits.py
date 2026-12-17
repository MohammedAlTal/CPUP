import numpy as np

from .benchmark_interaction_scores import LOWER, UPPER
from .retrieval_fit import retrieval_fit


def retrieval_splits(data, screen, sensitivity=False):
    """Fit each original split on whole doubles and construct labels only after issuing predictions."""
    if screen not in ("Norman","Wessels"):
        raise ValueError("Unknown evaluation screen.")
    norman = screen=="Norman"
    pairs, singles = data["parents"], data["singles"]
    for split in range(1,6):
        train = data["fit"][split-1] if norman else data["folds"]!=split
        held = ~train if norman else (~train & (data["support"].min(axis=1)>=30))
        history, query = pairs[train], pairs[held]
        scores, signs, threshold, ref = retrieval_fit(singles,data["controls"],history,data["doubles"][train],
                                                      query,archive=norman,sensitivity=sensitivity)
        additive = singles[query].sum(axis=1)
        seen = np.isin(query,np.unique(history)).sum(axis=1)
        base = dict(screen=screen,split=split,pairs=data["pairs"][held],genes=data["genes"],seen=seen,
                    train_n=int(train.sum()),scores=scores,signs=signs,threshold=threshold,additive=additive)
        if norman:
            diff = data["observed"][held]-ref
            yield dict(**base,endpoint="published",labels=(diff<LOWER)|(diff>UPPER),residual=diff)
        else:
            first = data["orientation_1"][held]-additive
            second = data["orientation_2"][held]-data["corroboration_singles"][query].sum(axis=1)
            valid = abs(second)>threshold
            replicated = valid & (abs(first)>threshold) & (np.sign(first)==np.sign(second))
            if not np.isfinite([first,second]).all():
                raise ValueError("An evaluation array has missing responses.")
            yield dict(**base,endpoint="concordant",labels=replicated,residual=second)
            yield dict(**base,endpoint="second_only",labels=valid,residual=second)
