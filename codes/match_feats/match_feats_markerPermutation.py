import numpy as np


def marker_permutation(screen, draw, strata):
    """Map every eligible gene to a unique donor in its frozen stratum."""
    screen_index = {"norman": 0, "wessels": 1}[screen]
    donor = np.arange(sum(len(group) for group in strata), dtype="<i4")
    if draw:
        rng = np.random.default_rng(np.random.SeedSequence([4480, screen_index, draw]))
        for group in strata:
            donor[group] = rng.permutation(group)
    return donor
