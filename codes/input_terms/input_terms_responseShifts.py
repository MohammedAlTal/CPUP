import numpy as np

from .matched_cpm import matched_cpm


def response_shifts(lanes, genes, role, control):
    """Compute each gene’s pseudobulk log2 CPM shift using the treated libraries’ lane mixture."""
    actual, expected = matched_cpm(lanes, genes, role, control)
    return np.log2(actual + 0.05) - np.log2(expected + 0.05)
