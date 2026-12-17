import numpy as np


def grouping_priorities(n_genes):
    """Assign one shared random rank per eligible gene in each of the 499 registered draws."""
    priorities = np.empty((499, n_genes), dtype="<i4")
    for draw in range(1, len(priorities) + 1):
        seed = np.random.SeedSequence([4480, 20261216, draw])
        priorities[draw - 1] = np.random.default_rng(seed).permutation(n_genes)
    return priorities
