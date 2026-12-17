import argparse
from pathlib import Path
import sys

from .freeze_pair_split import freeze_pair_split


def pair_split_cli() -> None:
    """Read the GEO cache and output paths and freeze the Norman pair split."""
    cache = Path.home() / ("Library/Caches" if sys.platform == "darwin" else ".cache")
    parser = argparse.ArgumentParser(description="Freeze the eligible Norman pairs and summarize target coverage.")
    parser.add_argument("--data-dir", type=Path, default=cache / "cdse" / "GSE133344")
    parser.add_argument("--output-dir", type=Path, default=Path("results/pair_split"))
    parser.add_argument("--chunk-size", type=int, default=500_000, help="Sparse matrix entries per chunk.")
    args = parser.parse_args()
    if args.chunk_size < 1:
        parser.error("--chunk-size must be positive")
    outputs = freeze_pair_split(args.data_dir, args.output_dir, args.chunk_size)
    print(outputs["manifest.json"].resolve())


if __name__ == "__main__":
    pair_split_cli()
