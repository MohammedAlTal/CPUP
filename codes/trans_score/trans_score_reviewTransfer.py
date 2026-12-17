"""Score frozen Norman–Wessels transfer predictions against untreated evaluation files."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from .attach_destination import attach_destination
from .transfer_contrasts import transfer_contrasts
from .transfer_pair_losses import transfer_pair_losses


def review_transfer(root, forecasts_dir, output):
    """Evaluate both closed forecast files, preserving screen, assay and pair as matched comparison units."""
    directions = [("norman", "wessels"), ("wessels", "norman")]
    paths = [forecasts_dir / f"{a}-to-{b}-predictions.csv.gz" for a, b in directions]
    if not all(path.is_file() for path in paths):
        raise ValueError("Both directed forecast files must exist before scoring.")
    tables = {}
    for (source, destination), path in zip(directions, paths):
        forecast = pd.read_csv(path)
        predictions = attach_destination(root, source, destination, forecast)
        losses = transfer_pair_losses(predictions)
        with np.load(root / "results/cross_panel_inputs" / (destination+".npz"), allow_pickle=False) as archive:
            parents = pd.DataFrame({k: archive[k] for k in ["target_a", "target_b"]},
                                   index=pd.Index(archive["pair_ids"], name="pair_id"))
        n = len(parents)
        weights = np.random.default_rng(4480).multinomial(n, np.full(n, 1/n), size=4000)
        scores, contrasts, influence = [], [], []
        with threadpool_limits(limits=1):
            for (scaling, group), frame in losses.groupby(["scaling","endpoint_group"]):
                group_scores, differences, leaves = transfer_contrasts(frame, weights, parents, group)
                scores.extend(dict(scaling=scaling, **row) for row in group_scores)
                contrasts.extend(dict(scaling=scaling, **row) for row in differences)
                influence.extend(dict(scaling=scaling, **row) for row in leaves)
        parts = {"group-transfer": pd.DataFrame(scores), "paired-contrasts": pd.DataFrame(contrasts),
                 "parent-omission": pd.DataFrame(influence), "pair-losses": losses}
        for name, frame in parts.items():
            tables.setdefault(name, []).append(frame.assign(source=source,destination=destination))
    output.mkdir(exist_ok=True, parents=True)
    for name, blocks in tables.items():
        suffix = ".csv.gz" if name == "pair-losses" else ".csv"
        options = {"compression":{"method":"gzip","mtime":0}} if suffix == ".csv.gz" else {}
        pd.concat(blocks,ignore_index=True).to_csv(output/(name+suffix),index=False,float_format="%.12g",**options)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--forecasts", type=Path)
    parser.add_argument("--output-dir", type=Path)
    args = parser.parse_args()
    review_transfer(args.root, args.forecasts or args.root/"results/screen_transfer_models",
                    args.output_dir or args.root/"results/screen_transfer_review")
