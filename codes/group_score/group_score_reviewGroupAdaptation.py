"""Summarize recovery of six RNA program groups from local doubles in each direction."""
import argparse
from pathlib import Path

import pandas as pd
from threadpoolctl import threadpool_limits

from .group_error_arrays import MODELS, group_error_arrays
from .group_recovery import group_recovery


def review_group_adaptation(input_path, output):
    """Write per-group thresholds and matched-budget errors for the two measured panels."""
    identifiers = ["source", "destination", "assay", "endpoint_group", "budget", "pair_id"]
    dtype = {key: "category" for key in identifiers}
    columns = [*identifiers, "n_programs", "outer_fold", "draw", "n_local", *MODELS]
    data = pd.read_csv(input_path, usecols=columns, dtype=dtype)
    parts = data.groupby(["source", "destination", "assay"], observed=True)
    screens = [("norman", "wessels"), ("wessels", "norman")]
    if set(parts.groups) != {(s, d, a) for s, d in screens for a in ("original", "cell_cycle")}:
        raise ValueError("Expected both transfer directions and both registered assays.")
    summaries, curves = [], []
    with threadpool_limits(limits=1):
        for (source, dest, assay), rows in parts:
            folds, pairs, draws = group_error_arrays(rows)
            if len(folds) != {"norman": 104, "wessels": 136}[dest]:
                raise ValueError("The registered number of held-out pairs changed.")
            summary, curve = group_recovery(folds, pairs, draws)
            for table, blocks in [(summary, summaries), (curve, curves)]:
                table.insert(0, "assay", assay)
                table.insert(0, "destination", dest)
                table.insert(0, "source", source)
                blocks.append(table)
    output = Path(output)
    output.mkdir(exist_ok=True, parents=True)
    for name, blocks in (("group-recovery", summaries), ("group-curves", curves)):
        pd.concat(blocks, ignore_index=True).to_csv(output / f"{name}.csv", index=False, float_format="%.12g")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=Path("results/group_adaptation/group-pair-errors.csv.gz"))
    parser.add_argument("--output-dir", type=Path, default=Path("results/group_adaptation"))
    args = parser.parse_args()
    review_group_adaptation(args.input, args.output_dir)
