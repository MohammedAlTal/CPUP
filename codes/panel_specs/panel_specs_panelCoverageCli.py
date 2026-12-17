import argparse
import logging
import sys
from pathlib import Path

from .audit_norman_panel import audit_norman_panel


def panel_coverage_cli() -> None:
    """Read command options and write the Norman marker review to the selected directory."""
    cache = Path.home() / ("Library/Caches" if sys.platform == "darwin" else ".cache")
    parser = argparse.ArgumentParser(description="Audit the six proposed Norman K562 marker panels.")
    parser.add_argument("--atlas", type=Path, default=Path("json/BMEN4480_GroupProject_CellPrograms.json"),
                        help="Converted program atlas JSON, relative to the current directory by default.")
    parser.add_argument("--data-dir", type=Path, default=cache / "cdse" / "GSE133344",
                        help="Directory for the four compressed GEO files. Complete inputs are reused.")
    parser.add_argument("--output-dir", type=Path, default=Path("results/panel_coverage"),
                        help="Directory for the tables, control membership and run manifest.")
    parser.add_argument("--chunk-size", type=int, default=500_000,
                        help="Number of sparse matrix entries to parse per chunk (default 500000).")
    args = parser.parse_args()
    if args.chunk_size < 1:
        parser.error("--chunk-size must be positive")
    if not args.atlas.is_file():
        parser.error("The program atlas was not found. Use --atlas or start in the project directory.")
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    outputs = audit_norman_panel(args.atlas, args.data_dir, args.output_dir, args.chunk_size)
    print(outputs["report"].resolve())
