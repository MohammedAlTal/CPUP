import numpy as np

from .cross_half_graph import cross_half_graph
from .graph_diagnostics import graph_diagnostics
from .rewire_signed import rewire_signed


def graph_bank(residual_halves, eligible, seeds):
    """Build one training-only program graph followed by independently rewired signed controls."""
    seeds = list(seeds)
    if len(set(seeds)) != len(seeds):
        raise ValueError("Null graph seeds must be unique.")
    real = cross_half_graph(residual_halves, eligible)
    bank = [real]
    for seed in seeds:
        null = rewire_signed(real, eligible, seed)
        graph_diagnostics(real, null)
        if np.any(null[~eligible]):
            raise ValueError("Null graph contains a marker-sharing or self edge.")
        bank.append(null)
    return np.stack(bank)
