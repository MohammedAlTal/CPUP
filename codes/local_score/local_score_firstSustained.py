import numpy as np


def first_sustained(values, budgets):
    """Identify the first tested budget meeting the criterion at every subsequent budget."""
    reached = np.logical_and.accumulate((np.asarray(values) >= 0)[::-1])[::-1]
    indices = np.flatnonzero(reached)
    return budgets[indices[0]] if len(indices) else "unreached"
