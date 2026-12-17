import numpy as np
import pandas as pd

from .benchmark_interaction_scores import LOWER, UPPER


def departure_profiles(d, screen, archive, controls, symbols, groups):
    """Align held-out scores with RNA, average repeated queries and count signed top-budget recoveries."""
    norman = screen == "Norman"
    hold = ~d["fit"] if norman else ((d["folds"] == np.arange(1,6)[:,None]) & (d["support"].min(1)>=30))
    keep = hold.any(0)
    indices = pd.Index(d["genes"]).get_indexer(symbols)
    np.testing.assert_array_equal(archive[screen+"_genes"], d["genes"])
    if indices.min() < 0 or keep.sum() != (122 if norman else 86):
        raise ValueError("Unexpected marker or pair coverage.")
    repeats = hold.sum(0)[keep]
    labels = np.zeros(d["doubles"].shape, dtype=bool)
    pred = np.zeros_like(d["doubles"], dtype=float)
    comparison = {k:np.zeros((len(keep), len(groups))) for k in ("ridge", "singles_tail")}
    split_scores = []
    for k, mask in enumerate(hold,1):
        key = screen + str(k)
        for source in (archive, controls):
            np.testing.assert_array_equal(source[key+"_pairs"],d["pairs"][mask])
        signed = archive[key+"_score"]*archive[key+"_direction"]
        pred[mask] += signed
        truth = archive[("published" if norman else "concordant")+str(k)+"_labels"]
        labels[mask] |= truth
        for name in comparison:
            comparison[name][mask] += controls[key+"_"+name]
        split_scores.append((mask[keep],signed[:,indices]))
    comparison = {k:v[keep]/repeats[:,None] for k,v in comparison.items()}
    pred, labels = pred[keep]/repeats[:,None], labels[keep]
    parents = d["parents"][keep]
    a, b = d["singles"][parents].transpose(1,0,2)
    reference = a + b
    if norman:
        residual = d["observed"][keep] - (d["controls"].astype("f4")+a.astype("f4")+b.astype("f4"))
        np.testing.assert_array_equal(labels,(residual<LOWER)|(residual>UPPER))
        first = residual
    else:
        first = d["orientation_1"][keep] - reference
        residual = d["orientation_2"][keep] - d["corroboration_singles"][parents].sum(1)
        cut = np.zeros(len(keep))
        for k, mask in enumerate(hold):
            train = d["folds"] != k+1
            diff = d["doubles"][train] - d["singles"][d["parents"][train]].sum(1)
            cut[mask] = np.quantile(abs(diff), .96)
        threshold = cut[keep,None]
        np.testing.assert_array_equal(labels, (abs(first)>threshold) & (abs(residual)>threshold) & (first*residual>0))
    # Select across all readouts before restricting to program genes.
    order = np.argsort(-abs(pred).ravel(),kind="stable")
    budget = pred.size//25
    calls = np.zeros_like(labels)
    calls.ravel()[order[:budget]] = True
    hits = calls & labels & (pred*residual>0)
    matrices = dict(measured=residual, partner=pred, no_change=-reference)
    if not norman:
        matrices["shared"] = first
    outside = np.ones(len(d["genes"]),dtype=bool)
    outside[indices[np.concatenate(groups)]] = False
    background = {k:np.median(v[:,outside],axis=1,keepdims=True) for k,v in matrices.items()}
    signals = {k:v[:,indices] for k,v in matrices.items()}
    summary = {k:np.column_stack([v[:,g].mean(1) for g in groups]) for k,v in signals.items()}
    summary.update(comparison)
    if not all(np.isfinite(x).all() for x in summary.values()):
        raise ValueError("Missing condition or score.")
    return dict(pairs=d["pairs"][keep], parents=d["targets"][parents], repeats=repeats,
                measured=labels[:,indices], hits=hits[:,indices], calls=calls[:,indices],
                all_positive=int(labels.sum()), all_hits=int(hits.sum()), budget=budget,
                boundary_tie=bool(abs(pred).ravel()[order[budget-1]]==abs(pred).ravel()[order[budget]]),
                signals=signals, summary=summary, background=background, splits=split_scores,
                abundance=d["controls"][indices], dispersion=d["singles"][:,indices].std(0))
