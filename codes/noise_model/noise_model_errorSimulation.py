import numpy as np
import pandas as pd

from .error_estimates import error_estimates


def error_simulation(parents, repeats=200):
    """Measure squared error against known population rank covariances under Gaussian cell noise."""
    rng = np.random.default_rng(44861)
    a = np.array([[1.,.1],[.9,.3],[.85,-.1],[.65,.55],[-.4,.8],[.05,.9],[.2,.7],[-.6,.25]])
    b = np.array([[.9,.1],[.3,.6],[-.2,.7],[.9,-.4],[.8,.4],[.5,.5],[.7,.05],[.4,-.5]])
    ix = np.triu_indices(8,1)
    rows = []
    for name,size in [("noise",0.),("signal",.7)]:
        s = size**2*a @ a.T
        total = np.sqrt(np.diag(s+b @ b.T+np.eye(8)))
        truth = (6/np.pi*np.arcsin(s/(2*np.outer(total,total))))[ix]
        for draw in range(repeats):
            common = size*rng.normal(size=(len(parents),2)) @ a.T
            x = common + rng.normal(size=(2,len(parents),2)) @ b.T + rng.normal(size=(2,len(parents),8))
            fits,_,_ = error_estimates(x,parents)
            for method,v in fits.items():
                rows.append(dict(setting=name,draw=draw,method=method,mse=np.mean((v[ix]-truth)**2)))
    return pd.DataFrame(rows)
