import argparse
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

from .fit_ridge_fold import RIDGE_PENALTY
from .sherlock_contrast import sherlock_contrast
from .sherlock_evaluate import sherlock_evaluate
from .sherlock_source import SHA256, SOURCE, sherlock_source


def sherlock_cli():
    """Score the SHERLOCK Norman split from compact local profiles or the pinned raw release."""
    parser = argparse.ArgumentParser(description="Reproduce the lab's pooled gene-level Norman comparison.")
    default = Path("results/sherlock_comparison")
    parser.add_argument("--input-dir", type=Path, default=default)
    parser.add_argument("--output-dir", type=Path, default=default)
    parser.add_argument("--cache", type=Path, default=Path.home() / "Library/Caches/cdse/sherlock")
    parser.add_argument("--from-archive", action="store_true", help="Fetch and verify 1.7 GB of original inputs.")
    args = parser.parse_args()
    out = args.output_dir
    out.mkdir(parents=True, exist_ok=True)
    compact = ["profiles.npz", "interaction-labels.csv", "reported-runs.csv"]
    with TemporaryDirectory(dir=out) as work:
        stage = Path(work)
        if args.from_archive:
            from .sherlock_extract import sherlock_extract

            runs = sherlock_source(args.cache)
            runs.to_csv(stage / compact[2], index=False)
            (stage / compact[1]).write_bytes((args.cache / "norman_genetic_interactions.csv").read_bytes())
            np.savez_compressed(stage / compact[0], **sherlock_extract(args.cache / "Norman_2019.h5ad"))
            inputs = stage
        else:
            inputs = args.input_dir
        checksums = {name: hashlib.sha256((inputs / name).read_bytes()).hexdigest() for name in compact}
        if not args.from_archive:
            receipt = json.loads((inputs / "manifest.json").read_text())
            if receipt["compact_sha256"] != checksums or receipt["original_sha256"] != SHA256:
                raise ValueError("Compact SHERLOCK inputs differ from the original receipt.")
        if checksums[compact[1]] != SHA256["norman_genetic_interactions.csv"] or RIDGE_PENALTY != .1:
            raise ValueError("The published interaction labels or fixed ridge penalty changed.")
        runs = pd.read_csv(inputs / compact[2], float_precision="round_trip")
        with np.load(inputs / compact[0], allow_pickle=False) as cache:
            profiles = dict(cache)
        scores, diagnostics, split, predictions = sherlock_evaluate(profiles, pd.read_csv(inputs / compact[1]), runs)
        if inputs != stage and out.resolve() != inputs.resolve():
            for name in compact:
                (stage / name).write_bytes((inputs / name).read_bytes())
        scores.to_csv(stage / "scores.csv", index=False, float_format="%.12g")
        diagnostics.to_csv(stage / "pair-diagnostics.csv", index=False, float_format="%.12g")
        split.to_csv(stage / "split.csv", index=False)
        pairs = split.loc[split.group.eq("held_out"), "combination"].to_numpy(dtype=str)
        np.savez_compressed(stage / "predictions.npz", labels=pairs, genes=profiles["genes"], **predictions)
        truth = profiles["effects"][pd.Index(profiles["labels"]).get_indexer(pairs)].astype(float)
        receipt = {"sources": SOURCE, "original_sha256": SHA256, "compact_sha256": checksums,
                   "seed": 42, "ridge_penalty": RIDGE_PENALTY, "n_genes": 3270,
                   "n_train_pairs": 109, "n_held_pairs": len(pairs), "n_held_cells": 6629,
                   "n_train_cells": 104626, "n_held_gene_pair_values": len(pairs) * 3270,
                   "metric": "Pearson r pooled over the 22 x 3270 measured and predicted RNA effects",
                   "gene_filter": "All cells, mean UMI > 0.5 or activated target, as in the lab notebooks",
                   "comparison": "Five reported SHERLOCK runs summarized by mean. Separate tutorial excluded.",
                   "local_contrast": sherlock_contrast(truth, predictions),
                   "outputs_sha256": {p.name: hashlib.sha256(p.read_bytes()).hexdigest()
                                      for p in stage.iterdir() if p.name not in compact}}
        (stage / "manifest.json").write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
        for path in stage.iterdir():
            path.replace(out / path.name)
    print(scores.to_string(index=False))


if __name__ == "__main__":
    sherlock_cli()
