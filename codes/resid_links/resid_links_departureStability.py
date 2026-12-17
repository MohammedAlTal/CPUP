import numpy as np

from .departure_rho import departure_rho


def departure_stability(p, name, groups):
    """Rerank after removing each parent, each marker or a pair-wide background offset."""
    x = p["summary"][name]
    idx = np.triu_indices(len(groups),1)
    edge = departure_rho(x)[idx]
    parents = np.stack([departure_rho(x[(p["parents"]!=symbol).all(1)])[idx]
                        for symbol in np.unique(p["parents"])])
    omitted = []
    for j, g in enumerate(groups):
        modified = x.copy()
        for marker in g:
            modified[:,j] = (x[:,j]*len(g)-p["signals"][name][:,marker])/(len(g)-1)
            omitted.append(departure_rho(modified)[idx])
    omitted = np.stack(omitted)
    centered = departure_rho(x-p["background"][name])[idx]
    return dict(rho=edge, centered=centered, parent_min=parents.min(0), parent_max=parents.max(0),
                marker_min=omitted.min(0), marker_max=omitted.max(0),
                parent_stable=(parents*edge>0).all(0), marker_stable=(omitted*edge>0).all(0),
                centered_stable=centered*edge>0)
