import numpy as np
from sklearn.ensemble import HistGradientBoostingClassifier
from threadpoolctl import threadpool_limits

from .benchmark_gene_ridge import benchmark_gene_ridge
from .replication_sum_only import replication_sum_only
from .retrieval_features import retrieval_features
from .retrieval_memory import retrieval_memory

FEATURES = {"sum_tail":5, "singles_tail":12, "unweighted":19, "partner":25}


def retrieval_fit(singles, control, history, observed, query, archive=False, sensitivity=False):
    """Cross-fit the residual features, train one pooled two-tail classifier per ablation and rank queries."""
    if (len(history)<10 or len(query)<1 or not np.isfinite(observed).all()
            or len({tuple(sorted(pair)) for pair in history})!=len(history)
            or np.any(history[:,0]==history[:,1]) or np.any(query[:,0]==query[:,1])):
        raise ValueError("Expected distinct complete training pairs and a separate query.")
    a,b = singles[history[:,0]],singles[history[:,1]]
    u,v = singles[query[:,0]],singles[query[:,1]]
    residual = observed-(a+b)
    threshold = np.quantile(abs(residual),.96)
    labels = np.concatenate([(residual>threshold).ravel(),(residual < -threshold).ravel()])
    folds = np.random.default_rng(4551).permutation(np.arange(len(history))%5)
    oof = np.empty((*residual.shape,11))
    for k in range(5):
        mask = folds==k
        oof[mask] = retrieval_memory(singles,history[~mask],residual[~mask],history[mask])
    transfer = retrieval_memory(singles,history,residual,query)
    train = retrieval_features(singles,history,control,oof)
    test = retrieval_features(singles,query,control,transfer)
    ref = control+u+v
    if archive:
        ref = control.astype("f4")+u.astype("f4")+v.astype("f4")
    estimates = {"ridge":control + benchmark_gene_ridge(a,b,observed,u,v)-ref,
                 "sum_ridge":control + replication_sum_only(a+b,observed,u+v)-ref,
                 "no_change":control-ref}
    scores = {key:abs(value) for key,value in estimates.items()}
    signs = {key:np.sign(value) for key,value in estimates.items()}
    scores["product"] = abs(u*v)
    signs["product"] = np.zeros_like(u)
    designs = {name:(train[:,:end],test[:,:end]) for name,end in FEATURES.items()}
    if sensitivity:
        normalized = np.empty_like(oof)
        for k in range(5):
            mask = folds==k
            normalized[mask] = retrieval_memory(singles,history[~mask],residual[~mask],history[mask],True)
        matched = retrieval_memory(singles,history,residual,query,True)
        designs["matched_support"] = (retrieval_features(singles,history,control,normalized),
                                      retrieval_features(singles,query,control,matched))
    with threadpool_limits(limits=1):
        for name, (x, z) in designs.items():
            model = HistGradientBoostingClassifier(max_iter=100, max_leaf_nodes=12, min_samples_leaf=60,
                        learning_rate=.06, l2_regularization=4, early_stopping=False, random_state=4551)
            model.fit(x,labels)
            above,below = model.predict_proba(z)[:,1].reshape(2,*u.shape)
            scores[name] = above+below
            signs[name] = np.sign(above-below)
    return scores, signs, threshold, ref
