import argparse
from pathlib import Path

from .development_ridge_analysis import development_ridge_analysis


def development_ridge_cli() -> None:
    """Read the development release locations and write the five-fold ridge results."""
    parser = argparse.ArgumentParser(description="Compare five-fold ridge predictions with parent addition in K562.")
    parser.add_argument("--addition-dir", type=Path, default=Path("results/development_addition"),
                        help="Directory containing the released development comparisons and single-score scales.")
    parser.add_argument("--split-dir", type=Path, default=Path("results/pair_split"),
                        help="Directory containing the frozen pair assignments.")
    parser.add_argument("--output-dir", type=Path, default=Path("results/development_ridge"),
                        help="Directory for fold fits, predictions, metrics and figures.")
    args = parser.parse_args()
    outputs = development_ridge_analysis(args.addition_dir, args.split_dir, args.output_dir)
    print(outputs["manifest.json"].resolve())


if __name__ == "__main__":
    development_ridge_cli()
