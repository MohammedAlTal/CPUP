import numpy as np
import pandas as pd

from ..fit_ridge_fold import fit_ridge_fold
from ..fit_ensemble_weights import fit_ensemble_weights


def replay_primary(inputs, primary):
    """Rebuild primary forecasts using the original scalar ridge and ensemble routines with nested pair folds."""
    programs, targets = pd.Index(inputs["programs"]), pd.Index(inputs["targets"])
    centers = programs.get_indexer(inputs["centers"])
    hidden = np.flatnonzero(~programs.isin(inputs["centers"]))
    full = inputs["full_single"]
    scale = np.maximum(.05, np.sqrt((full**2).mean(axis=0)))
    views = np.concatenate((full[None], inputs["half_single"].reshape(-1,*full.shape))) / scale
    pa = targets.get_indexer(inputs["target_a"])
    pb = targets.get_indexer(inputs["target_b"])
    a, b = views[:, pa], views[:, pb]
    terms = np.stack((a+b, np.abs(a-b), a*b), axis=-1)
    common = terms[:,:,centers].reshape(len(views), len(pa), -1)
    folds = inputs["folds"]
    errors = []
    for input_side in (0,1):
        truth = inputs["half_double"][0,1-input_side]
        measured = inputs["half_double"][0,input_side][:,centers] / scale[centers]
        measured = np.broadcast_to(measured, (len(views),*measured.shape))
        exported = primary.loc[primary.input_half.eq("AB"[input_side])].set_index(["panel_id","pair_id"])
        for arm in ("singles","measured"):
            for fold in range(1,6):
                outer_train = folds != fold
                outer_test = ~outer_train
                weight_terms, fold_predictions = [], []
                for k in hidden:
                    pieces = [terms[:,:,k], common]
                    if arm == "measured":
                        pieces.append(measured)
                    x = np.concatenate(pieces, axis=-1)
                    residual = truth[:,k]/scale[k] - x[0,:,0]
                    names = tuple(f"feature_{i}" for i in range(x.shape[-1]))
                    correction, _ = fit_ridge_fold(x[0,outer_train], residual[outer_train], x[0,outer_test], feature_names=names)
                    fold_predictions.append(correction)
                    oof = np.zeros(len(folds))
                    half_diff = np.zeros((10,len(folds)))
                    for other in np.unique(folds[outer_train]):
                        train = outer_train & (folds != other)
                        valid = folds == other
                        estimates, _ = fit_ridge_fold(x[0,train], residual[train], x[:,valid].reshape(-1, x.shape[-1]),
                                                     feature_names=names)
                        estimates = estimates.reshape(len(views),valid.sum())
                        oof[valid] = estimates[0]
                        half_diff[:,valid] = estimates[1::2]-estimates[2::2]
                    q, r = oof[outer_train], residual[outer_train]
                    d = half_diff[:,outer_train]
                    ad = x[1::2,outer_train,0]-x[2::2,outer_train,0]
                    weight_terms.append(dict(n_train_pairs=len(r),sum_q2=q@q,sum_qr=q@r,
                                             sum_half_addition_diff2=(ad**2).mean(axis=0).sum(),
                                             sum_half_addition_correction_diff=(ad*d).mean(axis=0).sum(),
                                             sum_half_correction_diff2=(d*d).mean(axis=0).sum()))
                weights = fit_ensemble_weights(pd.DataFrame(weight_terms)).repeatability_weight
                for k, q, w in zip(hidden, fold_predictions, weights):
                    old = exported.loc[programs[k]].loc[inputs["pair_ids"][outer_test]]
                    addition = terms[0,outer_test,k,0]
                    for method, amount in [("ridge",1.),("ensemble",w)]:
                        calculated = (addition + amount*q)*scale[k]
                        diff = np.max(np.abs(calculated-old[method+"_"+arm].to_numpy()))
                        errors.append(diff)
    error = float(np.max(errors))
    if error > 1e-8:
        raise ValueError(f"Primary original-ridge replay differed by {error:g} native units.")
    return error
