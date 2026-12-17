"""Fit the cross-panel orientation and sensitivity comparisons from disjoint-cell measurements."""

import argparse
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from .family_components import family_components
from .forecast_orientation import forecast_orientation
from .measurement_scenarios import measurement_scenarios


def fit_cross_panel(root, dataset, input_path, output):
    """Fit all prespecified arms on frozen folds, then publish predictions, parameters and donor maps."""
    with np.load(input_path, allow_pickle=False) as archive:
        data = dict(archive)
    n = {"norman": 104, "wessels": 136}[dataset]
    centers = list(data["centers"])
    if (len(data["folds"]) != n or len(np.unique(data["pair_ids"])) != n
            or set(centers) != {"glycolytic_enzymes", "g1s_replication"}
            or len(data["seeds"]) != 10):
        raise ValueError("The development cohort, central readouts or sampling partitions changed.")
    groups = {"predictions": [], "fits": [], "donors": []}
    with threadpool_limits(limits=1):
        for scenario, seed, rows, center, truth, n_center, n_truth, ids in measurement_scenarios(data, dataset, centers):
            if center.shape != (2, len(rows), len(ids)) or truth.shape != (2, len(rows), len(data["programs"])):
                raise ValueError(f"Incorrect two-view array shape for {scenario}.")
            if n_center.shape != (2, len(rows)) or n_truth.shape != n_center.shape or (n_center < 1).any() or (n_truth < 1).any():
                raise ValueError(f"Empty pair or cell view for {scenario}.")
            pcs = None
            if scenario == "family_parents":
                targets = pd.Index(data["targets"])
                subsets = [*combinations(range(1, 6), 2), *[(f,) for f in range(1, 6)]]
                pcs = family_components(root, dataset, targets, targets.get_indexer(data["target_a"][rows]),
                                        targets.get_indexer(data["target_b"][rows]), data["folds"][rows], subsets)
            for i, j in [(0, 1), (1, 0)]:
                pred, fit, mapping = forecast_orientation(
                    data, dataset, scenario, seed, rows, "AB"[i], "AB"[j], center[i], truth[j],
                    n_center[i], n_truth[j], ids, pcs)
                groups["predictions"].append(pred)
                groups["fits"].append(fit)
                if i == 0:
                    groups["donors"].append(mapping)
    output.mkdir(exist_ok=True, parents=True)
    family_path = root / "results/family_inputs" / (dataset + ".npz")
    hashes = {}
    with TemporaryDirectory(dir=output) as scratch:
        stage = Path(scratch)
        for label, frames in groups.items():
            path = stage / f"{dataset}-{label}.csv.gz"
            pd.concat(frames, ignore_index=True).to_csv(path, index=False, float_format="%.12g",
                                                        compression={"method": "gzip", "mtime": 0})
            hashes[path.name] = sha256(path.read_bytes()).hexdigest()
        receipt = {"dataset": dataset, "inputs_sha256": {str(input_path.name): sha256(input_path.read_bytes()).hexdigest(),
                   "family_inputs/" + family_path.name: sha256(family_path.read_bytes()).hexdigest()},
                   "programs": len(data["programs"]), "centers": centers, "development_pairs": n,
                   "ridge_penalty": .1, "repeatability_penalty": .25, "shuffle_seed": 4480, "output_sha256": hashes}
        manifest = f"{dataset}-model-receipt.json"
        (stage / manifest).write_text(json.dumps(receipt, indent=2) + "\n")
        for name in [*hashes, manifest]:
            (stage / name).replace(output / name)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--dataset", choices=["norman", "wessels"], required=True)
    parser.add_argument("--input-dir", type=Path)
    parser.add_argument("--output-dir", type=Path)
    args = parser.parse_args()
    folder = args.input_dir or args.root / "results/cross_panel_inputs"
    fit_cross_panel(args.root, args.dataset, folder / (args.dataset + ".npz"),
                    args.output_dir or args.root / "results/cross_panel_models")
