import numpy as np
from sklearn.linear_model import Ridge


def fit_embedding_ridge(
    coordinates: np.ndarray, scores: np.ndarray, training: np.ndarray, evaluation: np.ndarray,
    alphas: tuple[float, ...],
) -> tuple[dict, list[dict]]:
    """Standardize on training cells, fit each ridge penalty and predict the evaluation cells."""
    if np.any(training & evaluation) or not training.any() or not evaluation.any():
        raise ValueError("Training and evaluation cells must be disjoint and nonempty.")
    train_x = coordinates[training]
    center = train_x.mean(axis=0)
    spread = train_x.std(axis=0)
    divisor = np.where(spread == 0, 1., spread)
    train_x = (train_x - center) / divisor
    eval_x = (coordinates[evaluation] - center) / divisor
    predictions, parameters = {}, []
    for alpha in alphas:
        model = Ridge(alpha=alpha, fit_intercept=True, solver="cholesky").fit(train_x, scores[training])
        predictions[alpha] = model.predict(eval_x)
        if len(alphas) == 1:
            for j in range(coordinates.shape[1]):
                parameters.append({"coordinate": j, "train_mean": center[j], "train_divisor": divisor[j],
                                   "slopes": model.coef_[:, j], "intercepts": model.intercept_})
    return predictions, parameters
