"""Replay and attribute the matched co-response ridge gain on Norman development pairs."""
import argparse
from pathlib import Path
from tempfile import TemporaryDirectory

import pandas as pd

from .plot_program_attribution import plot_program_attribution
from .replay_program_losses import replay_program_losses
from .summarize_attribution import summarize_attribution


def review_norman_coresponse(root, output_dir):
    """Replay the frozen assignments, score the program and target contrasts, and draw their ranges."""
    root, output_dir = Path(root), Path(output_dir)
    registry = pd.read_csv(root / "results/shared_panel_freeze/endpoints.csv")
    labels = registry.loc[registry.role.eq("primary")].set_index("program_id").endpoint_label.to_dict()
    with TemporaryDirectory(prefix="norman-coresponse-") as scratch:
        losses, pairs, programs = replay_program_losses(root, scratch)
        summarize_attribution(losses, pairs, programs, output_dir, program_labels=labels)
    plot_program_attribution(root, output_dir, output_dir / "figures")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--output-dir", type=Path)
    args = parser.parse_args()
    review_norman_coresponse(args.root, args.output_dir or args.root / "results/coresponse_attribution")
