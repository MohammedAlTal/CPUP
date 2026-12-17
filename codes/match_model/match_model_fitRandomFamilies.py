"""Replay the biological families and refit their matched random controls on development folds."""
import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from ..random_family_features.iter_random_families import iter_random_families
from .development_inputs import development_inputs
from .family_pair_losses import family_pair_losses


def fit_random_families(root, output, n_draws=499):
    """Write biological and null errors for matched pairs, folds and feature budgets across both screens."""
    root, output = Path(root), Path(output)
    if not isinstance(n_draws, int) or n_draws < 1:
        raise ValueError("Specify a positive integer number of random draws.")
    output.mkdir(parents=True, exist_ok=True)
    losses, replay, identity_features = [], {}, {}
    with TemporaryDirectory(dir=output) as temporary, threadpool_limits(limits=1):
        stage = Path(temporary)
        for dataset in ("norman", "wessels"):
            data, pairs, parents = development_inputs(root, dataset)
            ref = root / "results/family_models" / f"{dataset}-development-common.csv.gz"
            reference = pd.read_csv(ref, float_precision="round_trip")
            families = sorted(set(data["masked_families"]))
            if len(families) != 5:
                raise ValueError("Five masked biological families are required.")
            replay[dataset], identity_features[dataset] = {}, {}
            remaining = {(draw, family) for draw in range(n_draws + 1) for family in families}
            for draw, family, full, halves in iter_random_families(root, dataset, n_draws, stage):
                if (draw, family) not in remaining:
                    raise ValueError(f"Unexpected or duplicate feature draw: {dataset}, {draw}, {family}.")
                remaining.remove((draw, family))
                if draw == 0:
                    mask = data["masked_families"] == family
                    difference = {}
                    for key, value in (("full_masked", full), ("half_masked", halves)):
                        archived = data[key][..., mask]
                        np.testing.assert_allclose(value, archived, atol=1e-12, rtol=0)
                        difference[key] = float(np.max(np.abs(value - archived)))
                    identity_features[dataset][family] = difference
                    full, halves = data["full_masked"][:, mask], data["half_masked"][:, :, :, mask]
                measured, deviation = family_pair_losses(dataset, family, data, pairs, parents, full, halves,
                                                         reference if draw == 0 else None)
                if draw == 0:
                    replay[dataset][family] = deviation
                losses.append(measured.assign(draw=draw))
                if family == families[-1] and (draw % 100 == 0 or draw == n_draws):
                    print(f"{dataset}: fitted {draw} of {n_draws} matched draws", flush=True)
            if remaining:
                raise ValueError(f"Missing {len(remaining)} randomized controls for {dataset}.")

        scores = pd.concat(losses, ignore_index=True)
        order = ["dataset", "family", "draw", "target_a", "target_b", "development_fold", "ridge_mae", "ensemble_mae"]
        scores = scores[order].sort_values(order[:5], ignore_index=True)
        summaries = scores.groupby(order[:3], as_index=False).agg(
            n_pairs=("target_a", "size"), ridge_mae=("ridge_mae", "mean"), ensemble_mae=("ensemble_mae", "mean"))
        scores.to_csv(stage / "pair-errors.csv.gz", index=False, float_format="%.12g",
                      compression={"method": "gzip", "mtime": 0})
        summaries.to_csv(stage / "draw-errors.csv", index=False, float_format="%.12g")
        receipt = dict(null_draws=n_draws, registered_folds=5, hidden_outcomes=32, identity_draw=0,
                       maximum_biological_replay_differences=replay,
                       maximum_reconstructed_feature_differences=identity_features)
        (stage / "fit-receipt.json").write_text(json.dumps(receipt, indent=2) + "\n")
        for item in stage.iterdir():
            item.replace(output / item.name)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--output-dir", type=Path)
    parser.add_argument("--n-draws", type=int, default=499)
    args = parser.parse_args()
    fit_random_families(args.root, args.output_dir or args.root / "results/random_family_models", args.n_draws)
