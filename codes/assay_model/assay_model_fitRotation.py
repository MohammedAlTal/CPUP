"""Fit and evaluate fixed-budget measured panels on the frozen Norman or Wessels pair folds."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from ..ensemble_parent_features import ensemble_parent_features
from .assay_forecasts import assay_forecasts
from .shared_design import shared_design
from .verify_original import verify_original


def fit_rotation(root, dataset, output):
    """Fit all measured panels against a shared baseline and register honest within-training panel selections."""
    sources = [root/"results"/directory/(dataset+".npz") for directory in ["cross_panel_inputs", "rotation_inputs"]]
    archive = root/"results/cross_panel_models"/(dataset+"-predictions.csv.gz")
    with np.load(sources[0], allow_pickle=False) as f:
        original = {k:f[k] for k in ["programs","centers","targets","folds","target_a","target_b","pair_ids","full_single",
                                      "half_single","half_double","half_double_cells","seeds"]}
    with np.load(sources[1], allow_pickle=False) as f:
        rotation = dict(f)
    hidden, base, common, scale, truth, a, b = shared_design(original, rotation, dataset)
    baseline, frames, losses, ranks = [], [], [], []
    panels = list(rotation["panels"])
    with threadpool_limits(limits=1):
        for j, assay in enumerate(["none", *panels]):
            measured, extra = None, None
            if j > 0:
                index = j-1
                full = rotation["full_single"][:, index]
                single_scale = np.maximum(.05, np.sqrt(np.square(full).mean(axis=0)))
                measured = rotation["half_double"][:, :, index] / single_scale
                if assay != "original":
                    halves = rotation["half_single"][:, :, :, index]
                    singles = np.concatenate((full[None], halves.reshape(-1, *full.shape))) / single_scale
                    extra = ensemble_parent_features(singles[:, a], singles[:, b]).reshape(len(singles), len(a), -1)
            forecasts, scores, rank = assay_forecasts(dataset, assay, original, hidden, scale, truth, base, common,
                                                     measured, extra, baseline)
            frames.append(forecasts)
            losses.extend(scores)
            ranks.extend(rank)
    predictions = pd.concat(frames, ignore_index=True)
    inner = pd.DataFrame(losses)
    keys = ["dataset","outer_fold","endpoint_group","model"]
    choices = inner.sort_values([*keys,"inner_mae","assay"], kind="stable").drop_duplicates(keys)
    choices = choices.rename(columns={"assay":"chosen_assay"})
    replay = verify_original(predictions, archive, int(original["seeds"][0]))
    sources += [archive]
    receipt = dict(dataset=dataset, n_pairs=len(a), panels=panels, n_hidden=len(hidden),
                   replay_max_native_error=replay, inputs_sha256={str(p.relative_to(root)):sha256(p.read_bytes()).hexdigest()
                                                                 for p in sources}, outputs_sha256={})
    outputs = {"predictions.csv.gz":predictions, "selection.csv":choices,
               "inner-losses.csv":inner, "rank.csv":pd.DataFrame(ranks)}
    output.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output) as temp:
        stage = Path(temp)
        for suffix, frame in outputs.items():
            name = dataset+"-"+suffix
            options = {"compression":{"method":"gzip","mtime":0}} if name.endswith(".gz") else {}
            frame.to_csv(stage/name, index=False, float_format="%.12g", **options)
            receipt["outputs_sha256"][name] = sha256((stage/name).read_bytes()).hexdigest()
        manifest = dataset+"-receipt.json"
        (stage/manifest).write_text(json.dumps(receipt, indent=2)+"\n")
        for name in [*receipt["outputs_sha256"],manifest]:
            (stage/name).replace(output/name)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dataset", choices=["norman","wessels"], required=True)
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--output-dir", type=Path)
    args = parser.parse_args()
    fit_rotation(args.root, args.dataset, args.output_dir or args.root/"results/rotation_models")
