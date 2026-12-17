import numpy as np
import pandas as pd
from scipy import sparse
from threadpoolctl import threadpool_limits

from .ensemble_display import PRIMARY_PROGRAMS
from .fit_pca_readout import fit_pca_readout
from .normalize_pca_counts import normalize_pca_counts


def fit_pca_pilot(
    counts: sparse.spmatrix, cells: pd.DataFrame, ucell_scores: pd.DataFrame, n_components: int = 32,
) -> dict[str, pd.DataFrame]:
    """Cross-fit the PCA readout across whole targets with training-only nested ridge selection."""
    panels = list(PRIMARY_PROGRAMS)
    cells = cells.reset_index(drop=True)
    if (counts.shape[0] != len(cells) or len(ucell_scores) != len(cells)
            or set(ucell_scores.columns) != set(panels) or cells["barcode"].duplicated().any()):
        raise ValueError("Provide one matched expression row and all four measured scores per unique barcode.")
    if cells[["barcode", "role", "fold", "gemgroup"]].isna().any().any():
        raise ValueError("The matched cell metadata need complete barcodes, roles, lanes and folds.")
    roles = cells["role"]
    single = roles.eq("single").to_numpy()
    fitting = roles.eq("fit_control").to_numpy()
    reference = roles.eq("reference_control").to_numpy()
    assignments = cells.loc[single, ["target", "fold"]].drop_duplicates()
    if (set(roles) != {"single", "fit_control", "reference_control"} or assignments["target"].isna().any()
            or assignments["target"].eq("").any() or assignments["target"].duplicated().any()
            or set(assignments["fold"]) != set(range(1, 6)) or cells.loc[~single, "fold"].ne(0).any()):
        raise ValueError("Each single target needs one of five folds and both control roles must have fold zero.")
    scores = ucell_scores[panels].to_numpy(dtype=float)
    if not np.isfinite(scores).all():
        raise ValueError("Measured UCell scores must be finite for every matched cell.")
    expression = normalize_pca_counts(counts)
    folds = cells["fold"].to_numpy()
    targets = cells["target"].fillna("").to_numpy()
    alphas = (0.1, 1.0, 10.0)
    predicted_cells, outer_fits, inner_fits, validation, readouts, inner_assignments = [], [], [], [], [], []
    with threadpool_limits(limits=2):
        for fold in range(1, 6):
            train_targets = np.sort(assignments.loc[assignments["fold"].ne(fold), "target"].to_numpy())
            shuffled = np.random.default_rng(4485 + fold).permutation(train_targets)
            grouped = pd.Series(np.arange(len(shuffled)) % 3 + 1, index=shuffled)
            inner_assignments.extend({"fold": fold, "target": t, "inner_fold": int(g)} for t, g in grouped.items())
            inner_ids = cells["target"].map(grouped).fillna(0).to_numpy(dtype=int)
            target_losses = {alpha: [] for alpha in alphas}
            for inner in range(1, 4):
                train = ((inner_ids > 0) & (inner_ids != inner)) | fitting
                validate = inner_ids == inner
                forecasts, diagnostics, _ = fit_pca_readout(expression, scores, train, validate, alphas, n_components)
                inner_fits.append({"fold": fold, "inner_fold": inner, **diagnostics,
                                   "n_train_targets": len(set(targets[train & single])),
                                   "n_evaluation_targets": len(set(targets[validate]))})
                for alpha in alphas:
                    cell_mse = np.square(forecasts[alpha] - scores[validate]).mean(axis=1)
                    target_mse = pd.Series(cell_mse, index=targets[validate]).groupby(level=0).mean()
                    target_losses[alpha].extend(target_mse.to_list())
                    validation.extend({"fold": fold, "inner_fold": inner, "alpha": alpha, "target": t,
                                       "validation_mse": error} for t, error in target_mse.items())
            selected = min(alphas, key=lambda a: np.mean(target_losses[a]))
            train = (single & (folds != fold)) | fitting
            heldout = (single & (folds == fold)) | reference
            forecasts, diagnostics, parameters = fit_pca_readout(
                expression, scores, train, heldout, (selected,), n_components,
            )
            outer_fits.append({"fold": fold, "alpha": selected, **diagnostics, "n_train_targets": len(train_targets),
                               "n_heldout_targets": len(set(targets[heldout & single])),
                               "n_heldout_single_cells": int((heldout & single).sum()),
                               "n_fit_controls": int(fitting.sum()), "n_reference_controls": int(reference.sum())})
            frame = cells.loc[heldout, ["barcode", "target", "gemgroup", "role"]].copy()
            frame["fold"] = fold
            frame[panels] = forecasts[selected]
            predicted_cells.append(frame)
            for item in parameters:
                slopes, offsets = item.pop("slopes"), item.pop("intercepts")
                readouts.extend({"fold": fold, "panel_id": p, "alpha": selected, **item,
                                 "slope": b, "intercept": b0} for p, b, b0 in zip(panels, slopes, offsets))
    return {"cell_predictions": pd.concat(predicted_cells, ignore_index=True), "outer_fits": pd.DataFrame(outer_fits),
            "inner_fits": pd.DataFrame(inner_fits), "ridge_validation": pd.DataFrame(validation),
            "readout_parameters": pd.DataFrame(readouts), "inner_target_folds": pd.DataFrame(inner_assignments)}
