import numpy as np
import pandas as pd
from scipy.stats import rankdata

from .error_estimates import METHODS, error_estimates


def error_evaluate(data, setting):
    """Reverse disjoint fit and validation views and keep each allocation as one descriptive repeat."""
    raw = data["without_L1"] if setting=="without_L1" else data["views"]
    blocks = [[0,2],[1,3]] if setting=="orientation" else [[0,1],[2,3]]
    names, parents = data["programs"], data["parents"]
    ix = np.triu_indices(len(names),1)
    m = list(METHODS)
    scores, modes, edges, leave = [],[],[],[]
    for j,partition in enumerate(raw):
        fits = [error_estimates(partition[block],parents) for block in blocks]
        paths = np.stack([[result[0][model][ix] for model in m] for result in fits])
        crossed, within = paths[:,m.index("cross")],paths[:,m.index("within")]
        # All tuning happens on the fitting side before the opposite target is inspected.
        losses = (paths-crossed[::-1,None,:])**2
        alt = (paths-within[::-1,None,:])**2
        ranks = rankdata(paths,axis=-1)
        ranks -= ranks.mean(-1,keepdims=True)
        denom = np.linalg.norm(ranks,axis=-1).prod(axis=0)
        agreement = np.divide((ranks[0]*ranks[1]).sum(1),denom,
                              out=np.full(len(m),np.nan),where=denom>0)
        info = dict(setting=setting,seed=44810+j)
        scores.append(pd.DataFrame(dict(**info,method=m,mse=losses.mean((0,2)),
                      within_mse=alt.mean((0,2)),rank_agreement=agreement,
                      dispersion=paths.std(axis=2).mean(axis=0),fit_gap=abs(paths[0]-paths[1]).mean(1),
                      forward_mse=losses[0].mean(1),reverse_mse=losses[1].mean(1))))
        held = np.stack([f[2][:,ix[0],ix[1]] for f in fits])
        leave.append(((paths[:,:,None,:]-held[::-1,None,:,:])**2).mean((0,3)))
        for side,f in enumerate(fits):
            modes.append(pd.DataFrame(dict(**info,side=side,mode=np.arange(len(names),0,-1),**f[1])))
        edges.append(paths)
    runs = pd.concat(scores,ignore_index=True)
    average = runs.groupby("method",sort=False)[["mse","within_mse","rank_agreement","dispersion","fit_gap"]].mean()
    average["rank_valid"] = runs.groupby("method").rank_agreement.count()
    average["allocations"] = len(raw)
    average["conditional_rank"] = average.rank_agreement
    average.loc[average.rank_valid!=len(raw),"rank_agreement"] = np.nan
    for baseline in ("within","cross","zero"):
        average["gain_vs_"+baseline] = 1-average.mse/average.loc[baseline,"mse"]
    summary = average.reset_index().assign(setting=setting)
    omitted = pd.DataFrame(np.mean(leave,axis=0).T,columns=m).assign(parent=np.unique(parents),setting=setting)
    values = np.stack(edges)
    estimates = pd.DataFrame(dict(setting=setting,program_a=names[ix[0]],program_b=names[ix[1]],
                             **dict(zip(m,values.mean((0,1)),strict=True))))
    estimates["adaptive_lo"],estimates["adaptive_hi"] = np.quantile(values[:,:,m.index("adaptive")].mean(1),[.05,.95],axis=0)
    return dict(allocations=runs,summary=summary,edges=estimates,modes=pd.concat(modes),omissions=omitted)
