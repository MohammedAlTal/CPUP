"""Score budgeted local ridge fitting and adaptation on the same held-out double perturbations."""

import argparse
from pathlib import Path

import pandas as pd
from threadpoolctl import threadpool_limits

from .summarize_curve import summarize_curve


def review_adaptation(input_path, output):
    """Write the learning curve, paired comparisons and sustained 90% recovery thresholds."""
    table = pd.read_csv(input_path, dtype={"budget": str})
    expected = {(s, d, a) for s, d in [("norman", "wessels"), ("wessels", "norman")]
                for a in ("original", "cell_cycle")}
    partitions = table.groupby(["source", "destination", "assay"], sort=True)
    if set(partitions.groups) != expected or table[["source", "destination", "assay"]].isna().any().any():
        raise ValueError("Expected the two registered transfer directions and assays.")
    out = {}
    with threadpool_limits(limits=1):
        for (source, destination, assay), rows in partitions:
            if rows.pair_id.nunique() != {"norman": 104, "wessels": 136}[destination]:
                raise ValueError("The number of registered destination pairs has changed.")
            for name, result in summarize_curve(rows).items():
                result.insert(0, "assay", assay)
                result.insert(0, "destination", destination)
                result.insert(0, "source", source)
                out.setdefault(name, []).append(result)
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    for name, frames in out.items():
        pd.concat(frames, ignore_index=True).to_csv(output / f"{name}.csv", index=False, float_format="%.12g")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=Path("results/local_adaptation/pair-errors.csv.gz"))
    parser.add_argument("--output-dir", type=Path, default=Path("results/local_adaptation"))
    args = parser.parse_args()
    review_adaptation(args.input, args.output_dir)
