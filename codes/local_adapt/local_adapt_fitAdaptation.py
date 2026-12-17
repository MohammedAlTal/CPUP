"""Predict fixed held-out doubles after calibrating either a transferred forecast or addition on local pairs."""
import argparse
from pathlib import Path
from tempfile import TemporaryDirectory

import pandas as pd
from threadpoolctl import threadpool_limits

from .adaptation_inputs import adaptation_inputs
from .assay_curve import assay_curve


def fit_adaptation(root, output):
    """Run both calibration directions and write auditable pair losses and nested sampling orders."""
    orders, losses = [], []
    with threadpool_limits(limits=1):
        for source, destination, assay, data, sampled, x, truth, anchors, archived in adaptation_inputs(root):
            if assay == "original":
                orders.append(sampled)
            curve = assay_curve(x, truth, anchors, archived, data["pair_ids"], data["folds"], sampled)
            losses.append(curve.assign(source=source, destination=destination, assay=assay))

    output.mkdir(parents=True, exist_ok=True)
    keys = ["source", "destination", "assay", "outer_fold", "pair_id", "draw", "budget", "n_local",
            "adapted", "local", "addition", "frozen_source", "archived_local_ensemble"]
    tables = {"sampling-orders.csv.gz": pd.concat(orders, ignore_index=True),
              "pair-errors.csv.gz": pd.concat(losses, ignore_index=True)[keys]}
    with TemporaryDirectory(dir=output) as tmp:
        for name, frame in tables.items():
            frame.to_csv(Path(tmp) / name, index=False, float_format="%.12g",
                         compression={"method": "gzip", "mtime": 0})
        for name in tables:
            (Path(tmp) / name).replace(output / name)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--root", type=Path, default=Path.cwd())
    cli.add_argument("--output-dir", type=Path)
    args = cli.parse_args()
    fit_adaptation(args.root, args.output_dir or args.root / "results/local_adaptation")
