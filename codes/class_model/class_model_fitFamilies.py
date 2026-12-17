import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
import pandas as pd

from .forecast_group import forecast_group


def fit_families(inputs, dataset, output):
    """Forecast fixed common anchors and each family's own panels without reading historical double outcomes."""
    with np.load(inputs, allow_pickle=False) as raw:
        data = dict(raw)
    names = pd.Index(data["targets"])
    a = np.concatenate((data["target_a"], data["test_target_a"])); b = np.concatenate((data["target_b"], data["test_target_b"]))
    folds = np.concatenate((data["folds"].astype(int), np.zeros(len(data["test_target_a"]), dtype=int)))
    if not np.array_equal(folds[:len(data["folds"])], data["folds"]) or not names.is_unique:
        raise ValueError("Invalid frozen folds or single-target names.")
    pa, pb = names.get_indexer(a), names.get_indexer(b)
    if min(pa.min(), pb.min()) < 0 or pd.MultiIndex.from_arrays([a, b]).has_duplicates:
        raise ValueError("Pair keys must be unique with two measured parents.")
    if (len(data["folds"]), len(a)-len(data["folds"])) != {"norman": (104, 27), "wessels": (136, 0)}[dataset]:
        raise ValueError("Pair inventory differs from frozen evaluation.")
    groups = sorted(set(data["families"]))
    if len(groups) != 5 or set(groups) != set(data["masked_families"]) or len(data["anchor_ids"]) != 32:
        raise ValueError("Require the same five families and 32 anchors for each screen.")
    output.mkdir(parents=True, exist_ok=True)
    receipts = {}
    all_weights, projections = [], {}
    for task in ("common", "own"):
        all_dev, all_locked = [], []
        for family in (["anchor_only", *groups] if task == "common" else groups):
            extra = None
            if task == "common":
                ids = data["anchor_ids"]
                full, half, truth = (data[key] for key in ("full_anchor","half_anchor","dev_anchor"))
                if family != "anchor_only":
                    subset = data["masked_families"] == family
                    extra = (np.asarray(data["full_masked"][:,subset], dtype=float),
                             np.asarray(data["half_masked"][:,:,:,subset], dtype=float))
                    if not all(np.isfinite(v).all() for v in extra):
                        raise ValueError(f"Masked inputs contain missing values for {family}.")
                    projections[f"{family}__panel_ids"] = data["masked_panel_ids"][subset]
            else:
                subset = data["families"] == family
                ids = data["panel_ids"][subset]
                full = data["full_panel"][:,subset]
                half = data["half_panel"][:,:,:,subset]
                truth = data["dev_panel"][:,subset]
            frames, parameters, pca = forecast_group(dataset, task, family, ids, full, half, truth,
                                                      (a,b), (pa,pb), folds, extra)
            all_weights.extend(parameters)
            projections.update(pca)
            for frame in frames:
                if frame.development_fold.iat[0]:
                    all_dev.append(frame)
                else:
                    all_locked.append(frame)
        for partition, frames in [("development",all_dev), ("frozen",all_locked)]:
            if not frames:
                continue
            merged = pd.concat(frames, ignore_index=True).sort_values(["family","target_a","target_b","panel_id"])
            filename = f"{dataset}-{partition}-{task}.csv.gz"
            merged.to_csv(output / filename, index=False, float_format="%.12g",compression={"method":"gzip","mtime":0})
            receipts[filename] = sha256((output / filename).read_bytes()).hexdigest()
    filename = f"{dataset}-model-fits.csv.gz"
    pd.concat(all_weights, ignore_index=True).to_csv(output / filename, index=False, float_format="%.12g",
                                                     compression={"method":"gzip","mtime":0})
    receipts[filename] = sha256((output / filename).read_bytes()).hexdigest()
    projections["target_ids"] = names.to_numpy(dtype=str)
    filename = f"{dataset}-training-projections.npz"
    np.savez_compressed(output / filename, **projections)
    receipts[filename] = sha256((output / filename).read_bytes()).hexdigest()
    report = {"dataset": dataset, "input_sha256": sha256(inputs.read_bytes()).hexdigest(),
              "development_pairs": len(data["folds"]), "prediction_only_pairs": int((folds == 0).sum()),
              "anchor_count": 32, "native_panel_count": len(data["panel_ids"]),
              "ridge_lambda": 0.1, "repeatability_lambda": 0.25, "family_components": 3,
              "partitions": 10, "output_sha256": receipts}
    (output / f"{dataset}-fit-receipt.json").write_text(json.dumps(report, indent=2) + "\n")
    print(f"{dataset}: {report['native_panel_count']} native panels, 32 common anchors, 5 held-out folds.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=fit_families.__doc__)
    parser.add_argument("--dataset", choices=["norman","wessels"], required=True)
    parser.add_argument("--input-dir", type=Path, default=Path("results/family_inputs"))
    parser.add_argument("--output-dir", type=Path, default=Path("results/family_models"))
    args = parser.parse_args()
    fit_families(args.input_dir / (args.dataset + ".npz"), args.dataset, args.output_dir)
