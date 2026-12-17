"""Train and evaluate Norman co-response ridge with whole targets excluded."""
import argparse
import json
import platform
from importlib.metadata import version
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from .iter_holdout_panels import iter_holdout_panels
from .predict_ridge_scope import predict_ridge_scope
from .verify_registered_ridge import verify_registered_ridge


def fit_target_holdout(root, output_dir):
    """Fit each target-excluded scope and the five known-parent reference folds on fixed matched draws."""
    root, output_dir = Path(root), Path(output_dir)
    with np.load(root / "results/family_inputs/norman.npz", allow_pickle=False) as source:
        targets, pa_names, pb_names, folds, programs, anchors, outcomes = [
            source[key] for key in ("targets", "target_a", "target_b", "folds", "anchor_ids", "full_anchor", "dev_anchor")]
    parents = pd.Index(targets).get_indexer(pa_names), pd.Index(targets).get_indexer(pb_names)
    test_targets = sorted(set(pa_names) | set(pb_names))
    if (len(targets) != 105 or len(set(targets)) != 105 or len(test_targets) != 70 or len(programs) != 32
            or len(set(programs)) != 32 or min(p.min() for p in parents) < 0 or len(folds) != 104
            or set(folds) != set(range(1, 6)) or len(set(map(frozenset, zip(pa_names, pb_names)))) != 104
            or np.any(pa_names == pb_names) or outcomes.shape != (104, 32) or anchors.shape != (105, 32)
            or not np.isfinite(anchors).all() or not np.isfinite(outcomes).all()):
        raise ValueError("The frozen 105 Norman singles, 104 development pairs and 32 programs are required.")
    rows = np.concatenate([np.flatnonzero((pa_names == key) | (pb_names == key)) for key in test_targets])
    np.testing.assert_array_equal(np.bincount(rows, minlength=len(outcomes)), np.full(len(outcomes), 2))
    held_target = np.concatenate([np.repeat(key, np.count_nonzero((pa_names == key) | (pb_names == key)))
                                  for key in test_targets])
    arrays = {"draws": np.arange(500), "programs": programs, "held_target": held_target, "target_a": pa_names[rows],
              "target_b": pb_names[rows], "development_fold": folds[rows], "truth": outcomes[rows],
              "bridge_target_a": pa_names, "bridge_target_b": pb_names, "bridge_development_fold": folds,
              "bridge_truth": outcomes}
    for prefix, n in [("", len(rows)), ("bridge_", len(folds))]:
        arrays[prefix + "losses"] = np.full((500, n, len(programs)), np.nan)
        for key in ("anchor_ridge_losses", "addition_losses", "biological_prediction", "scale"):
            arrays[prefix + key] = np.full((n, len(programs)), np.nan)
    memberships, splits, seen = [], [], []
    with threadpool_limits(limits=1):
        for key, panels, members in iter_holdout_panels(root, [*test_targets, None]):
            if key in seen or key not in [*test_targets, None] or panels.shape[:2] != (500, len(targets)):
                raise ValueError("Unexpected target split or number of matched assignments.")
            seen.append(key)
            label = "known-parent" if key is None else key
            memberships.append(members.assign(scope=label, held_target=key))
            if key is None:
                prefix = "bridge_"
                scales = np.maximum(.05, np.sqrt((anchors**2).mean(axis=0)))
                masks = [(folds == fold, int(fold)) for fold in range(1, 6)]
            else:
                prefix = ""
                scales = np.maximum(.05, np.sqrt((anchors[targets != key]**2).mean(axis=0)))
                masks = [((pa_names == key) | (pb_names == key), 0)]
            for test, fold in masks:
                train = ~test
                pca_parents = np.unique(np.r_[parents[0][train], parents[1][train]])
                if key is not None and key in targets[pca_parents]:
                    raise AssertionError("Held target found among training parents.")
                predicted, core, addition = predict_ridge_scope(
                    anchors, panels, parents, train, test, outcomes[train], scales)
                dest = np.flatnonzero(test) if key is None else np.flatnonzero(held_target == key)
                arrays[prefix + "losses"][:, dest] = np.abs(predicted - outcomes[test]) / scales
                arrays[prefix + "addition_losses"][dest] = np.abs(addition - outcomes[test]) / scales
                arrays[prefix + "anchor_ridge_losses"][dest] = np.abs(core - outcomes[test]) / scales
                arrays[prefix + "biological_prediction"][dest] = predicted[0]
                arrays[prefix + "scale"][dest] = scales
                splits.append(dict(scope=label, development_fold=fold, n_training_pairs=int(train.sum()),
                                   n_test_pairs=int(test.sum()), n_pca_parents=len(pca_parents),
                                   n_scaling_singles=len(targets) - int(key is not None),
                                   n_panels=panels.shape[2]))
    if set(seen) != set([*test_targets, None]):
        raise ValueError("At least one registered target holdout is missing.")
    if any(not np.isfinite(arr).all() for arr in arrays.values() if np.issubdtype(arr.dtype, np.number)):
        raise ValueError("Missing or nonfinite predictions.")
    replay = verify_registered_ridge(root, (pa_names, pb_names), anchors, parents, folds, programs, outcomes)
    output_dir.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output_dir) as temporary:
        stage = Path(temporary)
        np.savez_compressed(stage / "held-errors.npz", **arrays)
        pd.concat(memberships, ignore_index=True).to_csv(stage / "memberships.csv.gz", index=False,
                                                         compression={"method": "gzip", "mtime": 0})
        pd.DataFrame(splits).to_csv(stage / "training-scopes.csv", index=False)
        manifest = dict(screen="norman", development_pairs=len(folds), held_targets=len(test_targets),
                        n_scored_target_pair_contexts=len(rows), n_programs=len(programs), random_draws=499,
                        draw_zero="biological", bridge_folds=5, ridge_penalty=0.1, family_components=3,
                        score="abs(predicted - observed) / training-singles RMS (floor 0.05)",
                        parent_profile="held single enters prediction after panel construction and training",
                        additional_pair_fold_exclusion=False, registered_ridge_replay=replay,
                        versions={"python": platform.python_version(),
                                  **{pkg: version(pkg) for pkg in ("numpy", "pandas", "scikit-learn", "scipy")}})
        (stage / "fit-manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
        for file in stage.iterdir():
            file.replace(output_dir / file.name)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--output-dir", type=Path)
    args = parser.parse_args()
    fit_target_holdout(args.root, args.output_dir or args.root / "results/target_holdout")
