import argparse
from pathlib import Path
import sys

from .rna_pca_analysis import rna_pca_analysis


def rna_pca_cli() -> None:
    """Read cache paths and run the whole-target RNA versus PCA comparison."""
    cache = Path.home() / ("Library/Caches" if sys.platform == "darwin" else ".cache") / "cdse"
    parser = argparse.ArgumentParser(description="Recover four RNA programs in held-out K562 targets from PCA.")
    parser.add_argument("--data-dir", type=Path, default=cache / "GSE133344")
    parser.add_argument("--review-dir", type=Path, default=Path("data/program-panels/k562-review-v1"))
    parser.add_argument("--work-dir", type=Path, default=cache / "pca-pilot")
    parser.add_argument("--output-dir", type=Path, default=Path("results/rna_pca"))
    args = parser.parse_args()
    print(rna_pca_analysis(args.data_dir, args.review_dir, args.work_dir, args.output_dir).resolve())


if __name__ == "__main__":
    rna_pca_cli()
