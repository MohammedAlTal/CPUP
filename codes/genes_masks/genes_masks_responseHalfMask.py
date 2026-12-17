from collections.abc import Iterable

import numpy as np


def response_half_mask(n_cells: int, sorted_blocks: Iterable[np.ndarray], seed: int) -> np.ndarray:
    """Permute sorted cell positions within each block and deal alternating positions into half A."""
    generator = np.random.default_rng(seed)
    half_a = np.zeros(n_cells, dtype=bool)
    start = 0
    for positions in sorted_blocks:
        shuffled = generator.permutation(positions)
        half_a[shuffled[start::2]] = True
        start = (start + len(positions)) % 2
    return half_a
