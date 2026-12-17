import numpy as np

from .departure_rho import departure_rho
from .error_cross import error_cross


METHODS = {"single":"One view", "within":"Mean within views", "pooled":"Pooled responses",
           "scalar":"Scaled within views", "cross":"Crossed ranks", "positive":"Positive modes",
           "matched":"Size-matched crossing","adaptive":"Parent-weighted modes", "zero":"Zero edges"}


def error_estimates(views, parents):
    """Discount cross-view eigenmodes that depend heavily on one perturbation parent."""
    if parents.shape!=(views.shape[1],2) or (parents[:,0]==parents[:,1]).any():
        raise ValueError("Expected distinct parents for each double.")
    within,cross = error_cross(views)
    values,q = np.linalg.eigh(cross)
    keep = [(parents!=t).all(axis=1) for t in np.unique(parents)]
    if any(k.sum()<3 for k in keep):
        raise ValueError("Too few pairs after parent deletion.")
    deleted = np.stack([error_cross(views[:,k])[1] for k in keep])
    projected = np.diagonal(q.T @ deleted @ q,axis1=1,axis2=2)
    penalty = projected.var(0)*(len(deleted)-1)
    pos = np.maximum(values,0)
    weight = pos**2/np.maximum(pos**2+penalty,1e-30)
    adaptive = (q*(pos*weight)) @ q.T
    idx = np.triu_indices(len(values),1)
    slope = np.clip(within[idx] @ cross[idx]/max(within[idx] @ within[idx],1e-30),0,1)
    matched = min(1.,np.linalg.norm(adaptive[idx])/max(np.linalg.norm(cross[idx]),1e-30))
    matrices = dict(single=departure_rho(views[0]),within=within,pooled=departure_rho(views.mean(0)),
                    scalar=slope*within,cross=cross,positive=(q*pos) @ q.T,matched=matched*cross,
                    adaptive=adaptive,zero=np.zeros_like(cross))
    modes = dict(eigenvalue=values, penalty=penalty, weight=weight, retained=pos*weight)
    return matrices,modes,deleted
