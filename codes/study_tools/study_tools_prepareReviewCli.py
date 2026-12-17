import argparse
from pathlib import Path
import sys

from .assemble_review_dataset import assemble_review_dataset


def prepare_review_cli() -> None:
    """Read the panel and cache options and build the review dataset."""
    cache = Path.home() / ("Library/Caches" if sys.platform == "darwin" else ".cache")
    release = Path("data/program-panels/k562-review-v1")
    parser = argparse.ArgumentParser(description="Prepare the Norman K562 panel review counts and evidence.")
    parser.add_argument("--panel", type=Path, default=release / "panels.json", help="Proposed panel definition.")
    parser.add_argument("--data-dir", type=Path, default=cache / "cdse" / "GSE133344",
                        help="Directory for the cached GEO inputs.")
    parser.add_argument("--output-dir", type=Path, default=release, help="Directory for the versioned release.")
    parser.add_argument("--chunk-size", type=int, default=500_000, help="Sparse matrix entries per chunk.")
    args = parser.parse_args()
    if not args.panel.is_file():
        parser.error("Supply an existing --panel or start in the project directory.")
    if args.chunk_size < 1:
        parser.error("--chunk-size must be positive")
    outputs = assemble_review_dataset(args.panel, args.data_dir, args.output_dir, args.chunk_size)
    print(outputs["manifest"].resolve())


if __name__ == "__main__":
    prepare_review_cli()
