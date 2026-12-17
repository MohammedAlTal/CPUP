import hashlib

import numpy as np


def masked_tokens(indices, counts, barcode, vocab_ids, cls_id, excluded):
    """Delete genes before binning and sample with fixed per-barcode gene priorities and tie draws."""
    keep = ~excluded[indices]
    retained = indices[keep]
    values = counts[keep].astype(np.float32)
    if not len(values):
        raise ValueError(f"Empty scGPT input after masking for {barcode}.")
    seed = int.from_bytes(hashlib.sha256(f"4542/{barcode}".encode()).digest()[:8], "little")
    rng = np.random.default_rng(seed)
    priorities, ties = rng.random((2, len(vocab_ids)))
    limits = np.quantile(values, np.linspace(0, 1, 50))
    left = np.digitize(values, limits)
    right = np.digitize(values, limits, right=True)
    binned = np.ceil(ties[retained] * (right - left) + left).astype(np.float32)
    order = np.argsort(priorities[retained], kind="stable")[:1199]
    ids = np.insert(vocab_ids[retained[order]], 0, cls_id)
    return ids, np.insert(binned[order], 0, -2.0)
