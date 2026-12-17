import numpy as np


def feature_block(anchor, extra):
    """Append the same nine projected-family features to every anchor's three symmetric own features."""
    if extra is None:
        return anchor
    return np.concatenate((anchor, np.broadcast_to(extra[..., None, :], (*anchor.shape[:-1], extra.shape[-1]))), axis=-1)
