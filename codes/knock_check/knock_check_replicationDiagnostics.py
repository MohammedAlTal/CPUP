import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from .replication_sum_only import replication_sum_only
from .sherlock_contrast import sherlock_contrast


def replication_diagnostics():
    """Check whether fitting the sum alone explains the gain from the three-feature correction."""
    parser = argparse.ArgumentParser(description="Replay exploratory sum-only controls across screens.")
    parser.add_argument("--root", type=Path, default=Path.cwd())
    args = parser.parse_args()
    root = args.root / "results"
    out = root / "replication_controls"
    out.mkdir(exist_ok=True)
    rows, pairwise = [], []
    for name, source in [("Norman", "v1_freeze/development-predictions"), ("Wessels","wessels_replication/ensemble")]:
        d = pd.read_csv(root / (source + ".csv"))
        keys = ["target_a","target_b","development_fold"]
        wide = d.pivot(index=keys, columns="panel_id", values=["observed_shift","addition","ridge","scale"])
        y, a, ridge, scale = [wide[k].to_numpy() for k in ["observed_shift","addition","ridge","scale"]]
        fold = wide.index.get_level_values("development_fold")
        simple = np.empty_like(a)
        for k in range(1,6):
            mask = fold == k
            simple[mask] = replication_sum_only(a[~mask], y[~mask], a[mask])
        errors = [np.mean(np.abs(m-y)/scale, axis=1) for m in (a,simple,ridge)]
        delta = errors[1]-errors[2]
        samples = np.random.default_rng(4548).integers(len(y),size=(10000,len(y)))
        lo,hi = np.quantile(delta[samples].mean(axis=1),[.025,.975])
        rows.append([name,"standardized MAE",len(y),*[x.mean() for x in errors],delta.mean(),lo,hi])
        pairwise.append(wide.index.to_frame(index=False).assign(screen=name,addition=errors[0],
                                                               sum_only=errors[1],ridge=errors[2]))
    lab = root / "sherlock_comparison"
    with np.load(lab / "profiles.npz",allow_pickle=False) as raw:
        data = pd.DataFrame(raw["effects"].astype(float), index=raw["labels"])
    split = pd.read_csv(lab / "split.csv")
    train = split.group.eq("train").to_numpy()
    names = split.combination.str.split("+",expand=True,regex=False)
    a = data.loc[names[0]].to_numpy()+data.loc[names[1]].to_numpy()
    y = data.loc[split.combination].to_numpy()
    simple = replication_sum_only(a[train],y[train],a[~train])
    with np.load(lab / "predictions.npz",allow_pickle=False) as raw:
        np.testing.assert_array_equal(raw["labels"],split.combination[~train].to_numpy())
        np.testing.assert_allclose(raw["additive_model"], a[~train], atol=1e-12,rtol=0)
        ridge = raw["cdse_ridge"]
    estimates = [np.corrcoef(m.ravel(),y[~train].ravel())[0,1] for m in [a[~train],simple,ridge]]
    # The same pair resampling routine applies to both comparator forecasts.
    contrast = sherlock_contrast(y[~train], {"cdse_ridge":ridge, "additive_model":simple})
    rows.append(["SHERLOCK split","pooled Pearson r",len(simple),*estimates,estimates[2]-estimates[1],
                 *contrast["pair_bootstrap_95"]])
    table = pd.DataFrame(rows,columns=["screen","metric","pairs","addition","sum_only","ridge",
                                      "ridge_gain_over_sum_only","lower_95","upper_95"])
    table.to_csv(out/"control-scores.csv",index=False,float_format="%.15g")
    pd.concat(pairwise).to_csv(out/"pair-losses.csv",index=False,float_format="%.15g")
    print(table.to_string(index=False))


if __name__ == "__main__":
    replication_diagnostics()
