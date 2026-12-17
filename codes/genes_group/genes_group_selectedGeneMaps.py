import numpy as np


def selected_gene_maps(marker_slots, priorities):
    """Permute the same 70 selected genes among seven ten-gene panels using shared gene ranks."""
    slots = np.asarray(marker_slots)
    priorities = np.asarray(priorities)
    if (slots.shape != (7, 10) or slots.dtype.kind not in "iu" or priorities.ndim != 2
            or slots.min() < 0 or slots.max() >= priorities.shape[1]):
        raise ValueError("Expected seven groups of ten indices on the eligible gene axis.")
    selected = np.unique(slots)
    if len(selected) != slots.size:
        raise ValueError("The frozen biological panels must contain 70 distinct genes.")
    order = np.argsort(priorities[:, selected], axis=1)
    maps = np.empty((len(priorities) + 1, len(selected)), dtype=np.int32)
    maps[0] = np.arange(len(selected))
    maps[1:, np.searchsorted(selected, slots.ravel())] = order
    return selected, maps
