import numpy as np

from ..ensemble_parent_features import ensemble_parent_features


def fit_parent_components(full, halves, train_parents, parent_a, parent_b):
    """Fit three standardized PCs on training-parent targets and project every full and half single."""
    train = full[train_parents]
    mean = train.mean(axis=0)
    sd = train.std(axis=0)
    sd[np.ptp(train, axis=0) == 0] = 1.
    z = (train - mean) / sd
    _, spectrum, vt = np.linalg.svd(z, full_matrices=False)
    rank = np.sum(spectrum > np.finfo(float).eps * max(z.shape) * spectrum[0])
    if rank < 3:
        raise ValueError(f"Three family components required, training rank was {rank}.")
    # Fix the sign using each component's largest absolute loading for an auditable basis.
    axes = vt[:3].copy()
    axes *= np.sign(axes[np.arange(3), np.abs(axes).argmax(axis=1)])[:, None]
    pc_sd = spectrum[:3] / np.sqrt(len(train))
    scores = np.concatenate((full[None], halves.reshape(-1, *full.shape)), axis=0)
    components = (((scores - mean) / sd) @ axes.T) / pc_sd
    features = ensemble_parent_features(components[:, parent_a], components[:, parent_b])
    receipt = {"panel_center": mean, "panel_sd": sd, "loadings": axes, "pc_sd": pc_sd,
               "training_parent_indices": train_parents, "explained_fraction": spectrum[:3]**2 / np.sum(spectrum**2)}
    return features.reshape(*features.shape[:2], 9), receipt
