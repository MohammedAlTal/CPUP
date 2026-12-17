import numpy as np
from scipy import sparse
from sklearn.decomposition import PCA
from sklearn.linear_model import Ridge


def fit_pca_readout(
    expression: sparse.csr_matrix, scores: np.ndarray, training: np.ndarray, evaluation: np.ndarray,
    alphas: tuple[float, ...], n_components: int,
) -> tuple[dict, dict, list[dict]]:
    """Fit centered PCA and scaled ridge readouts on training cells, then transform evaluation cells."""
    if n_components < 1 or n_components >= min(training.sum(), expression.shape[1]):
        raise ValueError("The number of PCA components must be below both training matrix dimensions.")
    if np.any(training & evaluation) or not evaluation.any():
        raise ValueError("Supply disjoint nonempty training and evaluation cells.")
    pca = PCA(n_components=n_components, svd_solver="arpack", random_state=4485)
    train_pc = pca.fit_transform(expression[training])
    eval_pc = pca.transform(expression[evaluation])
    center = train_pc.mean(axis=0)
    spread = train_pc.std(axis=0, ddof=0)
    divisor = np.where(spread == 0, 1., spread)
    train_pc = (train_pc - center) / divisor
    eval_pc = (eval_pc - center) / divisor
    diagnostics = {"n_train_cells": int(training.sum()), "n_evaluation_cells": int(evaluation.sum()),
                   "n_components": n_components, "explained_variance_ratio": pca.explained_variance_ratio_.sum()}
    predictions, parameters = {}, []
    for alpha in alphas:
        model = Ridge(alpha=alpha, fit_intercept=True, solver="cholesky").fit(train_pc, scores[training])
        predictions[alpha] = model.predict(eval_pc)
        if len(alphas) == 1:
            for component, (mean, sd, variance) in enumerate(zip(center, divisor, pca.explained_variance_ratio_)):
                parameters.append({"component": component + 1, "pc_train_mean": mean, "pc_train_divisor": sd,
                                   "explained_variance_ratio": variance,
                                   "slopes": model.coef_[:, component], "intercepts": model.intercept_})
    return predictions, diagnostics, parameters
