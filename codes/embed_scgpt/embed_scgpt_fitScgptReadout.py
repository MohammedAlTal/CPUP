from collections.abc import Sequence

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from .ensemble_display import PRIMARY_PROGRAMS
from .fit_embedding_ridge import fit_embedding_ridge


def fit_scgpt_readout(
    embeddings: np.ndarray, barcodes: Sequence[str], cells: pd.DataFrame, scores: pd.DataFrame,
    inner_folds: pd.DataFrame,
) -> dict[str, pd.DataFrame]:
    """Tune and fit embedding readouts on the frozen target folds and predict each unseen target."""
    panels = list(PRIMARY_PROGRAMS)
    barcodes = pd.Index(barcodes)
    ordered = pd.Index(cells["barcode"])
    values = np.asarray(embeddings, dtype=np.float64)
    if (values.ndim != 2 or values.shape[0] != len(barcodes) or not values.shape[1]
            or barcodes.hasnans or ordered.hasnans or not barcodes.is_unique or not ordered.is_unique
            or not ordered.difference(barcodes).empty or not barcodes.difference(ordered).empty):
        raise ValueError("Supply one embedding per frozen barcode with complete, unique cell identifiers.")
    coordinates = values[barcodes.get_indexer(ordered)]
    if "barcode" in scores and not ordered.equals(pd.Index(scores["barcode"])):
        raise ValueError("Reference score barcodes must follow the frozen cell order.")
    if scores.index.name == "barcode" and not ordered.equals(scores.index):
        raise ValueError("Reference score barcodes must follow the frozen cell order.")
    if set(scores.columns) - {"barcode"} != set(panels) or len(scores) != len(cells):
        raise ValueError("The reference scores must contain the four frozen programs for every cell.")
    outcomes = scores[panels].to_numpy(dtype=np.float64)
    if not np.isfinite(coordinates).all() or not np.isfinite(outcomes).all():
        raise ValueError("Embedding coordinates and measured scores must be finite.")
    single = cells["role"].eq("single").to_numpy()
    fitting = cells["role"].eq("fit_control").to_numpy()
    reference = cells["role"].eq("reference_control").to_numpy()
    fold_ids = cells["fold"].to_numpy()
    targets = cells["target"].fillna("")
    assignments = cells.loc[single, ["target", "fold"]].drop_duplicates()
    folds = set(range(1, 6))
    if (set(cells["role"]) != {"single", "fit_control", "reference_control"}
            or cells["gemgroup"].isna().any() or targets[single].eq("").any()
            or set(assignments["fold"]) != folds or assignments["target"].duplicated().any()
            or np.any(fold_ids[~single] != 0) or set(inner_folds["fold"]) != folds
            or inner_folds.duplicated(["fold", "target"]).any()):
        raise ValueError("Single targets must occupy unique frozen folds and controls must have fold zero.")
    alphas = (0.1, 1., 10.)
    cell_predictions, diagnostics, validation, parameters = [], [], [], []
    with threadpool_limits(limits=2):
        for fold in sorted(folds):
            training_targets = assignments.loc[assignments["fold"].ne(fold), "target"]
            groups = inner_folds.loc[inner_folds["fold"].eq(fold)].set_index("target")["inner_fold"]
            if set(groups.index) != set(training_targets) or set(groups) != {1, 2, 3}:
                raise ValueError(f"Inner folds must partition exactly the training targets of outer fold {fold}.")
            inner_ids = targets.map(groups).fillna(0).to_numpy(dtype=int)
            target_losses = {alpha: [] for alpha in alphas}
            for inner in (1, 2, 3):
                train = fitting | (single & (inner_ids > 0) & (inner_ids != inner))
                evaluate = single & (inner_ids == inner)
                predictions, _ = fit_embedding_ridge(coordinates, outcomes, train, evaluate, alphas)
                for alpha in alphas:
                    cell_mse = np.square(predictions[alpha] - outcomes[evaluate]).mean(axis=1)
                    target_mse = pd.Series(cell_mse, index=targets[evaluate]).groupby(level=0).mean()
                    target_losses[alpha].extend(target_mse.to_list())
                    validation.extend({"fold": fold, "inner_fold": inner, "alpha": alpha, "target": target,
                                       "validation_mse": mse} for target, mse in target_mse.items())
            selected = min(alphas, key=lambda alpha: np.mean(target_losses[alpha]))
            train = fitting | (single & (fold_ids != fold))
            evaluate = reference | (single & (fold_ids == fold))
            predictions, weights = fit_embedding_ridge(coordinates, outcomes, train, evaluate, (selected,))
            diagnostics.append({"fold": fold, "alpha": selected, "n_train_targets": len(training_targets),
                                "n_heldout_targets": targets[single & evaluate].nunique(),
                                "n_train_cells": int(train.sum()), "n_heldout_single_cells": int((single & evaluate).sum()),
                                "n_fit_controls": int(fitting.sum()), "n_reference_controls": int(reference.sum()),
                                "n_coordinates": coordinates.shape[1]})
            frame = cells.loc[evaluate, ["barcode", "target", "gemgroup", "role"]].copy()
            frame["fold"] = fold
            frame[panels] = predictions[selected]
            cell_predictions.append(frame)
            for item in weights:
                slopes, intercepts = item.pop("slopes"), item.pop("intercepts")
                parameters.extend({"fold": fold, "alpha": selected, "panel_id": panel, **item,
                                   "slope": b, "intercept": b0} for panel, b, b0 in zip(panels, slopes, intercepts))
    return {"cell_predictions": pd.concat(cell_predictions, ignore_index=True), "outer_fits": pd.DataFrame(diagnostics),
            "ridge_validation": pd.DataFrame(validation), "readout_parameters": pd.DataFrame(parameters)}
