import numpy as np
from sklearn.tree import DecisionTreeRegressor

from ..fit_ridge_fold import fit_ridge_fold


TREE_FEATURES = ("sum", "absolute_difference")
MIN_LEAF = 12
SEED = 4480


def fit_residual_tree(train_x, train_y, held_x, depth):
    """Fit the training sum calibration, then learn its remaining residual with one shallow tree."""
    train_sum = train_x[:, :1]
    requested = np.concatenate([train_sum, held_x[:, :1]])
    residual = train_y - train_sum[:, 0]
    correction, params = fit_ridge_fold(train_sum, residual, requested, feature_names=("sum",))
    tree = DecisionTreeRegressor(max_depth=depth, min_samples_leaf=MIN_LEAF, criterion="squared_error",
                                 splitter="best", random_state=SEED)
    tree.fit(train_x, residual - correction[:len(train_y)])
    baseline = held_x[:, 0] + correction[len(train_y):]
    return baseline, baseline + tree.predict(held_x), params, tree
