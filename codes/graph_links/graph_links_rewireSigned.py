import numpy as np


def rewire_signed(adjacency, eligible, seed):
    """Switch equal-sign edges without changing signed degree, weight inventory or eligibility."""
    rng = np.random.default_rng(seed)
    starts, ends = np.nonzero(np.triu(adjacency, 1))
    edges = list(zip(starts.tolist(), ends.tolist()))
    occupied = set(edges)
    weights = adjacency[starts, ends]
    strata = [np.flatnonzero(weights > 0), np.flatnonzero(weights < 0)]

    # Fixed proposal budget per sign also terminates for graphs with immovable edges.
    for _ in range(4):
        for sign in rng.permutation(2):
            slots = strata[sign]
            if len(slots) < 2:
                continue
            budget = 8 * len(slots)
            first = slots[rng.integers(len(slots), size=budget)].tolist()
            second = slots[rng.integers(len(slots), size=budget)].tolist()
            orientations = rng.integers(0, 4, size=budget).tolist()
            for i, j, orientation in zip(first, second, orientations):
                a, b = edges[i]
                c, d = edges[j]
                if a == c or a == d or b == c or b == d:
                    continue
                if orientation & 1:
                    a, b = b, a
                if orientation & 2:
                    c, d = d, c
                u, v = min(a, c), max(a, c)
                x, y = min(b, d), max(b, d)
                if ((u, v) in occupied or (x, y) in occupied
                        or not eligible[u, v] or not eligible[x, y]):
                    continue
                occupied.remove(edges[i])
                occupied.remove(edges[j])
                edges[i], edges[j] = (u, v), (x, y)
                occupied.update((edges[i], edges[j]))
    result = np.zeros_like(adjacency)
    if edges:
        starts, ends = np.array(edges).T
        result[starts, ends] = weights
        result[ends, starts] = weights
    return result
