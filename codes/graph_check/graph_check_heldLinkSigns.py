import numpy as np
import pandas as pd


def held_link_signs(archive, edges):
    """Check training edge signs on omitted combinations in both crossed cell views, without refitting."""
    with np.load(archive) as inputs:
        programs = pd.Index(inputs["programs"])
        targets = pd.Index(inputs["targets"])
        a, b = (targets.get_indexer(inputs[k]) for k in ["target_a", "target_b"])
        singles = inputs["half_single"][0]
        departures = inputs["half_double"][0] - singles[:, a] - singles[:, b]
        folds = inputs["folds"]
    summary, observed = [], []
    for fold, fits in edges.groupby("outer_fold"):
        r = departures[:, folds == fold]
        centered = r - r.mean(axis=1, keepdims=True)
        norm = np.linalg.norm(centered, axis=1, keepdims=True)
        unit = np.divide(centered, norm, out=np.full_like(centered, np.nan), where=norm > 0)
        crossed = unit[0].T @ unit[1]
        for graph, rows in fits.groupby("graph"):
            i, j = programs.get_indexer(rows.source), programs.get_indexer(rows.target)
            if min(i.min(), j.min()) < 0:
                raise ValueError("Unrecognized program in graph.")
            sign = np.sign(rows.weight.to_numpy())
            forward, reverse = crossed[i, j], crossed[j, i]
            valid = np.isfinite(forward) & np.isfinite(reverse)
            agreement = (sign*forward > 0) & (sign*reverse > 0)
            summary.append(dict(outer_fold=fold, graph=graph, n_held_pairs=r.shape[1], n_edges=len(rows),
                                n_defined=int(valid.sum()), agree_both=int((valid & agreement).sum()),
                                signed_mean_held_r=np.mean((sign*(forward+reverse)/2)[valid])))
            if graph == "real":
                observed.append(rows.assign(r_A_to_B=forward, r_B_to_A=reverse, both_signs_match=agreement))
    return pd.DataFrame(summary), pd.concat(observed, ignore_index=True)
