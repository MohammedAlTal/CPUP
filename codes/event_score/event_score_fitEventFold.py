import numpy as np
from sklearn.ensemble import HistGradientBoostingClassifier
from threadpoolctl import threadpool_limits

from ..ensemble_parent_features import ensemble_parent_features
from ..fit_ridge_fold import FEATURE_NAMES, fit_ridge_fold
from ..retrieval_features import retrieval_features
from ..retrieval_fit import FEATURES
from ..retrieval_memory import retrieval_memory

MODELS = ("calibrated", "ridge", "partner", "singles_tail", "unweighted")


def fit_event_fold(singles, history, training_doubles, query):
    """Fit the regressions and inner-cross-fitted classifiers using the outer training doubles."""
    if (training_doubles.shape != (len(history), singles.shape[1]) or len(history) < 10
            or not np.isfinite(training_doubles).all() or not np.isfinite(singles).all()):
        raise ValueError("Training outcomes must match the complete historical pair and program axes.")
    scale = np.maximum(.05, np.sqrt((singles**2).mean(axis=0)))
    residual = training_doubles - singles[history].sum(axis=1)
    cutoff = np.quantile(np.abs(residual), .90, axis=0)
    if np.any(cutoff <= 0):
        raise ValueError("Positive training cutoffs are required for cross-program ranking.")
    reference = residual / scale
    standardized = singles / scale
    train_x = ensemble_parent_features(standardized[history[:, 0]], standardized[history[:, 1]])
    test_x = ensemble_parent_features(standardized[query[:, 0]], standardized[query[:, 1]])
    scores, signs, estimates = {}, {}, {}
    for name, width in [("calibrated", 1), ("ridge", 3)]:
        estimates[name] = np.empty((len(query), len(scale)))
        for j in range(len(scale)):
            correction, _ = fit_ridge_fold(train_x[:, j, :width], reference[:, j], test_x[:, j, :width],
                                           feature_names=FEATURE_NAMES[:width])
            estimates[name][:, j] = correction * scale[j]
        scores[name] = np.abs(estimates[name]) / cutoff
        signs[name] = np.sign(estimates[name]).astype(int)
    labels = np.concatenate([(residual > cutoff).ravel(), (residual < -cutoff).ravel()])
    if len(np.unique(labels)) != 2:
        raise ValueError("Both event and ordinary training labels are required.")
    folds = np.random.default_rng(4551).permutation(np.arange(len(history)) % 5)
    memories = np.empty((*residual.shape, 11))
    for fold in range(5):
        inner = folds == fold
        memories[inner] = retrieval_memory(standardized, history[~inner], reference[~inner], history[inner])
    held_memory = retrieval_memory(standardized, history, reference, query)
    # Program scores already measure shifts relative to their lane-matched controls.
    zero = np.zeros(len(scale))
    x = retrieval_features(standardized, history, zero, memories)
    z = retrieval_features(standardized, query, zero, held_memory)
    with threadpool_limits(limits=1):
        for name in ("partner", "singles_tail", "unweighted"):
            model = HistGradientBoostingClassifier(max_iter=100, max_leaf_nodes=12, min_samples_leaf=60,
                    learning_rate=.06, l2_regularization=4, early_stopping=False, random_state=4551)
            model.fit(x[:, :FEATURES[name]], labels)
            above, below = model.predict_proba(z[:, :FEATURES[name]])[:, 1].reshape(2, len(query), -1)
            scores[name] = above + below
            signs[name] = np.sign(above - below).astype(int)
    return cutoff, scores, signs, estimates
