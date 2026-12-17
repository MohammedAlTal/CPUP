import numpy as np
from scipy.optimize import linear_sum_assignment


def match_control_factors(first, second):
    """Match factors across disjoint control halves by cosine and compare their leading genes."""
    left = first / np.linalg.norm(first, axis=1, keepdims=True)
    right = second / np.linalg.norm(second, axis=1, keepdims=True)
    similarity = left @ right.T
    rows, cols = linear_sum_assignment(-similarity)
    matches = []
    for i, j in zip(rows, cols):
        genes_a = set(np.argsort(-first[i], kind="stable")[:25])
        genes_b = set(np.argsort(-second[j], kind="stable")[:25])
        matches.append((int(i + 1), int(j + 1), similarity[i, j], len(genes_a & genes_b)))
    return matches
