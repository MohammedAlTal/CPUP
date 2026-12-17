import numpy as np


def matching_strata(stable_ids, detection, log_cpm):
    """Split sorted genes at seven alternating detection/abundance medians, breaking ties by stable ID."""
    groups = [np.arange(len(stable_ids))]
    for level in range(7):
        covariate = detection if level % 2 == 0 else log_cpm
        children = []
        for positions in groups:
            order = np.lexsort((stable_ids[positions], covariate[positions]))
            ordered = positions[order]
            split = len(ordered) // 2
            children.extend((ordered[:split], ordered[split:]))
        groups = children
    return [group[np.argsort(stable_ids[group])] for group in groups]
