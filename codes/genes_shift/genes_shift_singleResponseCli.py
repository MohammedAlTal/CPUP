import argparse
from pathlib import Path

from .single_response_analysis import single_response_analysis


def single_response_cli() -> None:
    """Read the release and results paths and measure single-activation responses."""
    parser = argparse.ArgumentParser(description="Measure signed K562 program responses and split-half repeatability.")
    parser.add_argument("--input-dir", type=Path, default=Path("data/program-panels/k562-review-v1"),
                        help="Directory containing the signed-off panel, S-control evidence and raw counts.")
    parser.add_argument("--output-dir", type=Path, default=Path("results/single_responses"),
                        help="Destination for tables, figures and a checksum manifest.")
    args = parser.parse_args()
    outputs = single_response_analysis(args.input_dir, args.output_dir)
    print(outputs["manifest.json"].resolve())


if __name__ == "__main__":
    single_response_cli()
