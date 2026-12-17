import argparse
from pathlib import Path
import sys

from .development_addition_analysis import development_addition_analysis


def development_addition_cli() -> None:
    """Read input locations and generate the development measurements and additive forecasts."""
    cache = Path.home() / ("Library/Caches" if sys.platform == "darwin" else ".cache")
    parser = argparse.ArgumentParser(description="Measure Norman development doubles and evaluate raw addition.")
    parser.add_argument("--data-dir", type=Path, default=cache / "cdse" / "GSE133344")
    parser.add_argument("--split-dir", type=Path, default=Path("results/pair_split"))
    parser.add_argument("--panel", type=Path, default=Path("data/program-panels/k562-review-v1/panels.json"))
    parser.add_argument("--single-dir", type=Path, default=Path("results/single_responses"))
    parser.add_argument("--output-dir", type=Path, default=Path("results/development_addition"))
    parser.add_argument("--chunk-size", type=int, default=500_000, help="Sparse matrix entries per chunk.")
    args = parser.parse_args()
    if args.chunk_size < 1:
        parser.error("--chunk-size must be positive")
    outputs = development_addition_analysis(args.data_dir, args.split_dir, args.panel, args.single_dir,
                                          args.output_dir, args.chunk_size)
    print(outputs["manifest.json"].resolve())


if __name__ == "__main__":
    development_addition_cli()
