import argparse
from pathlib import Path

from .render_publication_figures import render_publication_figures


def publication_figures_cli() -> None:
    """Read the release location and export the course figures from its frozen tables."""
    parser = argparse.ArgumentParser(description="Render the Norman K562 figure atlas from verified release tables.")
    parser.add_argument("--root", type=Path, default=Path.cwd(), help="Project root containing the released results")
    parser.add_argument("--output-dir", type=Path, help="Defaults to results/publication inside the project root")
    args = parser.parse_args()
    print(render_publication_figures(args.root, args.output_dir or args.root / "results/publication"))


if __name__ == "__main__":
    publication_figures_cli()
