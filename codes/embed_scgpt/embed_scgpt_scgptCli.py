import argparse
from pathlib import Path
import sys

import torch

from .scgpt_analysis import scgpt_analysis


def scgpt_cli() -> None:
    """Read compute and cache options and run the frozen scGPT comparison."""
    cache = Path.home() / ("Library/Caches" if sys.platform == "darwin" else ".cache") / "cdse"
    default_device = "cuda" if torch.cuda.is_available() else "mps" if torch.backends.mps.is_available() else "cpu"
    parser = argparse.ArgumentParser(description="Recover four K562 RNA programs from frozen scGPT embeddings.")
    parser.add_argument("--data-dir", type=Path, default=cache / "GSE133344")
    parser.add_argument("--pca-dir", type=Path, default=Path("results/rna_pca"))
    parser.add_argument("--work-dir", type=Path, default=cache / "scgpt-pilot")
    parser.add_argument("--output-dir", type=Path, default=Path("results/scgpt"))
    parser.add_argument("--device", choices=("cuda", "mps", "cpu"), default=default_device)
    parser.add_argument("--batch-size", type=int, default=8)
    args = parser.parse_args()
    print(scgpt_analysis(args.data_dir, args.pca_dir, args.work_dir, args.output_dir, args.device, args.batch_size))


if __name__ == "__main__":
    scgpt_cli()
