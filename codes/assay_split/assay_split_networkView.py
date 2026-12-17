import numpy as np


def network_view(edges, experiment, view, agreement, signs, weights):
    """Mark supported disjoint-marker links and preserve the evidence for every tested link."""
    result = edges.copy()
    result["experiment"] = experiment
    result["view"] = view
    result["eligible"] = agreement & result.shared_markers.eq(0) & (weights >= .35)
    result["sign"] = np.select([signs > 0, signs < 0], ["positive", "negative"], default="mixed")
    result["weight"] = weights
    return result
