import argparse
from pathlib import Path
import sys

import torch

from .masking_analysis import masking_analysis


def masking_cli():
    """Select the device and data paths for the marker and matched-control comparison."""
    root = Path.home() / ("Library/Caches" if sys.platform == "darwin" else ".cache") / "cdse"
    device = "cuda" if torch.cuda.is_available() else "mps" if torch.backends.mps.is_available() else "cpu"
    parser = argparse.ArgumentParser(description="Mask 21 program markers and matched controls in PCA and scGPT.")
    parser.add_argument("--data-dir", type=Path, default=root / "GSE133344")
    parser.add_argument("--pca-dir", type=Path, default=Path("results/rna_pca"))
    parser.add_argument("--work-dir", type=Path, default=root / "masking")
    parser.add_argument("--output-dir", type=Path, default=Path("results/masking"))
    parser.add_argument("--device", choices=("mps", "cuda", "cpu"), default=device)
    parser.add_argument("--batch-size", type=int, default=8)
    args = parser.parse_args()
    print(masking_analysis(**vars(args)))


if __name__ == "__main__":
    masking_cli()
