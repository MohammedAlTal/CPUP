import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from ..cross_fit_weight_terms import cross_fit_weight_terms
from ..ensemble_parent_features import ensemble_parent_features
from ..fit_ensemble_weights import fit_ensemble_weights
from ..fit_ridge_fold import fit_ridge_fold


def verify_ridge_replay(input_dir, model_dir, ablation_dir):
    """Rebuild the original v1 ridge and ten-split ensemble separately on every common anchor in both screens."""
    reports = {}
    for dataset in ["norman", "wessels"]:
        with np.load(input_dir / f"{dataset}.npz", allow_pickle=False) as source:
            targets = pd.Index(source["targets"])
            pa, pb = targets.get_indexer(source["target_a"]), targets.get_indexer(source["target_b"])
            folds = source["folds"]
            full, halves = source["full_anchor"].astype(float), source["half_anchor"].astype(float)
            truth, ids = source["dev_anchor"], source["anchor_ids"]
            pair_keys = pd.MultiIndex.from_arrays([source["target_a"],source["target_b"]],names=["target_a","target_b"])
        archive = pd.read_csv(model_dir / f"{dataset}-development-common.csv.gz").query("family == 'anchor_only'")
        scale = np.maximum(.05, np.sqrt((full**2).mean(axis=0)))
        result = np.empty_like(truth, dtype=float)
        ridge = np.empty_like(result)
        for outer in sorted(np.unique(folds)):
            train = folds != outer
            terms, corrections = [], []
            for j in range(len(ids)):
                x = ensemble_parent_features(full[pa,j]/scale[j],full[pb,j]/scale[j])
                r = truth[:,j]/scale[j] - x[:,0]
                a, b = [ensemble_parent_features(halves[:,h,pa,j].T/scale[j],halves[:,h,pb,j].T/scale[j])
                        for h in (0,1)]
                terms.append(cross_fit_weight_terms(x[train],r[train],folds[train],a[train],b[train]))
                q, _ = fit_ridge_fold(x[train],r[train],x[~train])
                corrections.append(q)
            weights = fit_ensemble_weights(pd.DataFrame(terms))
            correction = np.stack(corrections,axis=1) * scale
            addition = full[pa[~train]] + full[pb[~train]]
            ridge[~train] = addition + correction
            result[~train] = addition + correction * weights.repeatability_weight.to_numpy()
        for col, values in [("ridge",ridge),("ensemble",result)]:
            published = archive.pivot(index=["target_a","target_b"],columns="panel_id",values=col).loc[pair_keys, ids]
            delta = np.max(np.abs(published.to_numpy() - values))
            if delta > 1e-9:
                raise ValueError(f"{dataset} {col} native RMS replay failed: {delta:g}.")
            reports[f"{dataset}_{col}_maximum_native_difference"] = delta

    old = pd.read_csv(ablation_dir / "oof-predictions.csv").query("role == 'primary'")
    new = pd.read_csv(model_dir / "norman-development-common.csv.gz").query("family == 'anchor_only'")
    keys = ["target_a","target_b","development_fold","panel_id"]
    for earlier, current in [("addition","addition"),("sum","calibrated_sum"),("sum_difference_product","ridge")]:
        reference = old.loc[old.model.eq(earlier)].rename(columns={"program_id":"panel_id"})
        match = new.merge(reference[keys + ["predicted"]], on=keys, how="inner", validate="one_to_one")
        if len(match) != 104*32:
            raise ValueError("Norman ablation anchor coverage changed.")
        delta = (match[current] / match.scale - match.predicted).abs().max()
        if delta > 1e-9:
            raise ValueError(f"Norman {current} ablation replay failed: {delta:g}.")
        reports[f"norman_{current}_maximum_ablation_difference"] = delta
    return reports


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=verify_ridge_replay.__doc__)
    parser.add_argument("--input-dir",type=Path,default=Path("results/family_inputs"))
    parser.add_argument("--model-dir",type=Path,default=Path("results/family_models"))
    parser.add_argument("--ablation-dir",type=Path,default=Path("results/program_ablation"))
    args = parser.parse_args()
    for label, delta in verify_ridge_replay(args.input_dir,args.model_dir,args.ablation_dir).items():
        print(f"{label}: {delta:.3g}")
