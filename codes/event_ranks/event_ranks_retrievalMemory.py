import numpy as np


def retrieval_memory(singles, history, residual, query, equal_support=False):
    """Pool past departures sharing one parent, with the other parent's similarity setting the weight."""
    if residual.shape != (len(history), singles.shape[1]) or len(history)==0:
        raise ValueError("Training residuals must align with historical pairs.")
    if set(map(tuple,np.sort(history,axis=1))) & set(map(tuple,np.sort(query,axis=1))):
        raise ValueError("A query pair was included in its own history.")
    units = singles / np.maximum(np.linalg.norm(singles, axis=1, keepdims=True), 1e-12)
    cosine = np.clip(units @ units.T, -1., 1.)
    common = np.zeros((len(query),len(history)))
    matched = np.zeros_like(common)
    for j in (0,1):
        for k in (0,1):
            same = query[:, j, None] == history[None, :, k]
            sim = cosine[query[:, 1-j, None], history[None, :, 1-k]]
            common += same
            matched += same*np.exp(2*(sim-1))
    if equal_support:
        matched *= common.sum(axis=1,keepdims=True)/np.maximum(matched.sum(axis=1,keepdims=True),1e-12)
    x = np.column_stack([residual, abs(residual), residual**2])
    prior = 2*x.mean(axis=0)
    result = []
    for weights in (common, matched):
        support = weights.sum(axis=1,keepdims=True)
        moment = (weights @ x + prior)/(support+2)
        signed, size, second = np.split(moment,3,axis=1)
        result += [signed,size,np.sqrt(np.maximum(0,second-signed**2)),np.broadcast_to(support,signed.shape)]
    return np.stack([np.broadcast_to(col, result[0].shape) for col in
                     (residual.mean(0),abs(residual).mean(0),residual.std(0),*result)],axis=-1)
