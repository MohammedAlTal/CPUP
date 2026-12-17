import argparse
from pathlib import Path

from .wessels_analysis import wessels_analysis
from .wessels_extract import wessels_extract
from .wessels_freeze import wessels_freeze


def wessels_replication_cli():
    """Check the frozen THP-1 design, extract the cells and reproduce all four fits."""
    parser = argparse.ArgumentParser(description="Reproduce the Wessels paired knockdown analysis.")
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--output", type=Path)
    parser.add_argument("--from-source", action="store_true", help="Verify original inputs and rebuild the cell extract.")
    args = parser.parse_args()
    freeze = args.root / "results/wessels_freeze"
    extract = args.root / "data/program-panels/thp1-review-v1/eligible-cells.csv.gz"
    if args.from_source:
        pairs, panels = wessels_freeze(args.root, freeze)
        cells = wessels_extract(args.root, pairs, panels)
        extract.parent.mkdir(parents=True, exist_ok=True)
        cells.to_csv(extract, index=False, compression={"method": "gzip", "mtime": 1})
    print(wessels_analysis(freeze, extract, args.output or args.root / "results/wessels_replication"))


if __name__ == "__main__":
    wessels_replication_cli()
