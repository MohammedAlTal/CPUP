import argparse
from pathlib import Path

from .program_graph_analysis import program_graph_analysis


def program_graph_cli() -> None:
    """Draw each K562 program view from the published single-response tables."""
    parser = argparse.ArgumentParser(description="Plot program correlations across measured single activations.")
    parser.add_argument("--measurement-dir", type=Path, default=Path("results/single_responses"))
    parser.add_argument("--panel", type=Path, default=Path("data/program-panels/k562-review-v1/panels.json"))
    parser.add_argument("--output-dir", type=Path, default=Path("results/program_correlations"))
    args = parser.parse_args()
    outputs = program_graph_analysis(args.measurement_dir, args.panel, args.output_dir)
    print(outputs["manifest.json"].resolve())


if __name__ == "__main__":
    program_graph_cli()
