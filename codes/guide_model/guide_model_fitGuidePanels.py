"""Refit Wessels measured-panel predictions using opposite guide orders on the same registered pairs."""
import argparse
import json
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from .fixed_truth_design import fixed_truth_design
from .forecast_guide_view import forecast_guide_view
from .guide_design import guide_design
from .verify_guide_replay import verify_guide_replay


def fit_guide_panels(root, output):
    """Forecast hidden RNA across matched mixed, reciprocal-guide and fixed-truth measurements and verify replay."""
    results = root / "results"
    sources = [results / folder / "wessels.npz" for folder in
               ["cross_panel_inputs", "rotation_inputs", "guide_panel_inputs"]]
    archive = results / "cross_panel_models/wessels-predictions.csv.gz"
    with np.load(sources[0], allow_pickle=False) as h:
        frozen = {k: h[k] for k in ["programs","centers","targets","folds","target_a","target_b","pair_ids","full_single",
                                    "half_single","half_double","half_double_cells","guide_pair_idx","guide_double","guide_double_cells"]}
    with np.load(sources[1], allow_pickle=False) as h:
        rotation = dict(h)
    with np.load(sources[2], allow_pickle=False) as h:
        inputs = dict(h)
    design = guide_design(frozen, rotation, inputs)
    primary = {**inputs, "input_cells": inputs["n_cells"], "truth_cells": inputs["n_cells"]}
    secondary, fixed = fixed_truth_design(design, inputs)
    output.mkdir(parents=True, exist_ok=True)
    receipt = dict(screen="wessels", n_pairs=86, n_folds=5, n_outcomes=30, panels=inputs["panels"].tolist(),
                   input_sha256={str(p.relative_to(root)): sha256(p.read_bytes()).hexdigest() for p in sources+[archive]},
                   output_sha256={})
    with threadpool_limits(limits=1), TemporaryDirectory(dir=output) as temp:
        stage = Path(temp)
        for name, features, view in [("predictions.csv.gz", design, primary),
                                     ("fixed-truth-predictions.csv.gz", secondary, fixed)]:
            table = pd.concat([forecast_guide_view(s, side, features, view)
                               for s in view["scenarios"] for side in (0, 1)], ignore_index=True)
            if name == "predictions.csv.gz":
                receipt["original_replay_max_native_error"] = verify_guide_replay(table, archive)
            table.to_csv(stage / name, index=False, float_format="%.12g", compression={"method":"gzip","mtime":0})
            receipt["output_sha256"][name] = sha256((stage/name).read_bytes()).hexdigest()
        (stage/"receipt.json").write_text(json.dumps(receipt, indent=2)+"\n")
        for name in [*receipt["output_sha256"], "receipt.json"]:
            (stage/name).replace(output/name)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--output-dir", type=Path)
    args = parser.parse_args()
    fit_guide_panels(args.root, args.output_dir or args.root/"results/guide_panel_models")
