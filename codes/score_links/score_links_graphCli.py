import argparse
from pathlib import Path

from .graph_analysis import graph_analysis


def graph_cli():
    """Run the nested Norman graph comparison from the frozen development tables on CPU."""
    parser = argparse.ArgumentParser(description="Compare graph-guided predictions with all 81 one-neighbor maps.")
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--output-dir", type=Path)
    args = parser.parse_args()
    print(graph_analysis(args.root, args.output_dir or args.root / "results/graph_guided"))


if __name__ == "__main__":
    graph_cli()
