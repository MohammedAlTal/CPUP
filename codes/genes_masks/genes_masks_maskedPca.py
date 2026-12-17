import pandas as pd

from .fit_pca_pilot import fit_pca_pilot


def masked_pca(inputs: dict, removed) -> dict[str, pd.DataFrame]:
    """Drop the masked count columns before library scaling and refit the original nested PCA readout."""
    genes = pd.Index(inputs["genes"]["symbol"])
    excluded = pd.Index(list(removed))
    counts = inputs["counts"]
    if counts.shape[1] != len(genes) or not genes.is_unique or genes.hasnans:
        raise ValueError("Each count column must have one distinct gene symbol.")
    if len(excluded) not in (0, 21) or not excluded.is_unique or not excluded.isin(genes).all():
        raise ValueError("Use an empty baseline mask or 21 distinct symbols from the shared gene background.")
    expression = counts[:, ~genes.isin(excluded)] if len(excluded) else counts
    fits = fit_pca_pilot(expression, inputs["cells"], inputs["scores"], n_components=32)
    order = ["fold", "target", "inner_fold"]
    expected = inputs["inner_folds"][order].sort_values(order, ignore_index=True)
    actual = fits["inner_target_folds"][order].sort_values(order, ignore_index=True)
    if not expected.equals(actual):
        raise ValueError("PCA tuning must preserve the archived inner target folds.")
    return fits
