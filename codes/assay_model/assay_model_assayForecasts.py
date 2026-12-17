import numpy as np
import pandas as pd

from ..cross_panel_review.endpoint_groups import endpoint_groups
from .fit_orientation import fit_orientation


def assay_forecasts(dataset, assay, data, hidden, scale, target, base, common, measured, extra_parents, baseline):
    """Predict each hidden fold and score candidate assay and rank choices using only the other four folds."""
    folds = data["folds"]
    n_pairs, n_programs = len(folds), len(hidden)
    frames, selection, ranks = [], [], []
    groups = endpoint_groups().loc[hidden].endpoint_group.to_numpy()
    candidate = measured is not None
    orientation_errors = []
    for side in range(2):
        outcome = target[1-side]
        extra = common
        if candidate:
            assay_values = np.broadcast_to(measured[side], (len(base), n_pairs, 2))
            extra = np.concatenate((common, assay_values), axis=-1)
        predictions, errors = fit_orientation(base, extra, outcome, folds, candidate, candidate)
        orientation_errors.append(errors)
        if extra_parents is None:
            matched_singles = baseline[side] if candidate else predictions
            matched_measured = predictions
        else:
            expanded = np.concatenate((common, extra_parents), axis=-1)
            matched_singles, _ = fit_orientation(base, expanded, outcome, folds, False, False)
            matched_measured, _ = fit_orientation(base, np.concatenate((expanded, assay_values), axis=-1),
                                                  outcome, folds, False, False)
        frame = pd.DataFrame(dict(dataset=dataset, assay=assay, pair_id=np.repeat(data["pair_ids"], n_programs),
                                  development_fold=np.repeat(folds, n_programs), input_half="AB"[side],
                                  truth_half="BA"[side], panel_id=np.tile(hidden, n_pairs), scale=np.tile(scale, n_pairs),
                                  observed=(outcome*scale).ravel()))
        for model in ["ridge", "ensemble"]:
            frame[model] = (predictions[model]*scale).ravel()
            frame["matched_"+model+"_singles"] = (matched_singles[model]*scale).ravel()
            frame["matched_"+model+"_measured"] = (matched_measured[model]*scale).ravel()
        frame["ridge_rank1"] = (predictions["ridge_rank1"]*scale).ravel()
        frames.append(frame)
        if not candidate:
            baseline.append(predictions)
    combined = pd.concat(frames, ignore_index=True)
    combined["ridge_rank_selected"] = combined.ridge
    if candidate:
        for fold in sorted(set(folds)):
            losses = {model: np.mean([view[fold][model] for view in orientation_errors], axis=0)
                      for model in ("ridge", "ensemble", "ridge_rank1")}
            rank1 = losses["ridge_rank1"].mean()
            rank2 = losses["ridge"].mean()
            chosen = 1 if rank1 <= rank2 else 2
            rows = combined.development_fold.eq(fold)
            if chosen == 1:
                combined.loc[rows, "ridge_rank_selected"] = combined.loc[rows, "ridge_rank1"]
            ranks.append(dict(dataset=dataset, outer_fold=fold, assay=assay, rank1_mae=rank1,
                              rank2_mae=rank2, chosen_rank=chosen))
            for group in [*sorted(set(groups)), "All hidden programs"]:
                mask = np.ones(n_programs, dtype=bool) if group == "All hidden programs" else groups == group
                for model in ["ridge", "ensemble"]:
                    selection.append(dict(dataset=dataset, outer_fold=fold, assay=assay, endpoint_group=group,
                                          model=model, n_hidden=int(mask.sum()), inner_mae=losses[model][mask].mean()))
    return combined, selection, ranks
