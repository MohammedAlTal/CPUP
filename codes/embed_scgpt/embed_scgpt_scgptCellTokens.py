from hashlib import sha256

import numpy as np
import torch


def scgpt_cell_tokens(token_ids, counts, cls_token, barcode, seed):
    """Bin positive gene counts, sample up to 1,199 gene tokens, and prepend CLS."""
    if len(counts) == 0:
        raise ValueError(f"No detected genes in the matched vocabulary for {barcode}")
    # The pinned collator uses NumPy's legacy RNG for ties and torch.randperm for sampling.
    digest = sha256(f"{seed}\0{barcode}".encode("utf-8")).digest()
    tie_seed = int.from_bytes(digest[:4], "little")
    sample_seed = int.from_bytes(digest[4:12], "little")
    counts = counts.astype(np.float32, copy=False)
    boundaries = np.quantile(counts, np.linspace(0, 1, 50))
    left = np.digitize(counts, boundaries)
    right = np.digitize(counts, boundaries, right=True)
    ranks = np.random.RandomState(tie_seed).rand(len(counts)) * (right - left) + left
    binned = np.ceil(ranks).astype(np.float32)
    if len(token_ids) > 1199:
        generator = torch.Generator(device="cpu").manual_seed(sample_seed)
        chosen = torch.randperm(len(token_ids), generator=generator)[:1199].numpy()
        token_ids = token_ids[chosen]
        binned = binned[chosen]
    return np.insert(token_ids, 0, cls_token), np.insert(binned, 0, -2.0)
