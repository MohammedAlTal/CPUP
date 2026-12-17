import argparse
from pathlib import Path
import sys

from .evaluate_frozen_v1 import evaluate_frozen_v1
from .freeze_v1_ensemble import freeze_v1_ensemble


def ensemble_v1_cli() -> None:
    """Freeze the development-trained ensemble or evaluate the frozen test release."""
    parser = argparse.ArgumentParser(description="Freeze or evaluate the Norman v1 ensemble.")
    parser.add_argument("phase", choices=("freeze", "evaluate"))
    parser.add_argument("--project-dir", type=Path, default=Path.cwd())
    cache = Path.home() / ("Library/Caches" if sys.platform == "darwin" else ".cache")
    parser.add_argument("--data-dir", type=Path, default=cache / "cdse/GSE133344")
    args = parser.parse_args()
    if args.phase == "freeze":
        output = freeze_v1_ensemble(args.project_dir)
    else:
        output = evaluate_frozen_v1(args.project_dir, args.data_dir)
    print((output / "manifest.json").resolve())


if __name__ == "__main__":
    ensemble_v1_cli()
