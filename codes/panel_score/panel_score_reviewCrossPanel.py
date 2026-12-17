"""Review incremental forecasting value of a central assay scored on a separate half of each double."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from .endpoint_groups import endpoint_groups
from .event_recovery import event_recovery
from .paired_losses import paired_losses
from .parent_sensitivity import parent_sensitivity
from .plot_measured_gain import plot_measured_gain
from .relationship_errors import relationship_errors
from .replay_primary import replay_primary
from .sensitivity_contrasts import sensitivity_contrasts
from .validate_views import validate_views


def review_cross_panel(root, output):
    """Validate both screens, recompute primary models, summarize paired gains and plot group estimates."""
    overall, detail, pairs, parents, events, relationships, differences = [], [], [], [], [], [], {}
    contrasts = []
    output.mkdir(parents=True, exist_ok=True)
    for dataset, seed in [("norman",4480),("wessels",4500)]:
        directory = root / "results/cross_panel_models"
        data = pd.read_csv(directory / f"{dataset}-predictions.csv.gz")
        donor = pd.read_csv(directory / f"{dataset}-donors.csv.gz")
        with np.load(root / "results/cross_panel_inputs" / f"{dataset}.npz", allow_pickle=False) as f:
            inputs = dict(f)
        validate_views(root, dataset, data, inputs, donor)
        primary = data.loc[data.scenario.eq("mixed") & data.seed.eq(seed)].copy()
        with threadpool_limits(limits=1):
            differences[dataset] = replay_primary(inputs, primary)
            summ, breakdown, paired = paired_losses(data, dataset, seed)
        overall.append(summ)
        detail.append(breakdown)
        pairs.append(paired)
        parents.append(parent_sensitivity(paired, seed))
        contrasts.append(sensitivity_contrasts(paired, dataset, seed))
        events.append(event_recovery(primary, dataset))
        relationships.append(relationship_errors(primary, dataset))
    frames = {"overall.csv":overall, "primary-breakdown.csv":detail, "pair-errors.csv.gz":pairs,
              "sensitivity-contrasts.csv":contrasts, "parent-sensitivity.csv":parents, "primary-events.csv":events, "primary-correlations.csv":relationships}
    for name, pieces in frames.items():
        opts = {"compression":{"method":"gzip","mtime":0}} if name.endswith(".gz") else {}
        pd.concat(pieces, ignore_index=True).to_csv(output / name, index=False, float_format="%.12g", **opts)
    membership = endpoint_groups()
    membership["role"] = np.where(membership.index.isin(inputs["centers"]), "central", "hidden")
    membership.to_csv(output / "hidden-program-groups.csv")
    (output / "model-replay.json").write_text(json.dumps(differences, indent=2)+"\n")
    plot_measured_gain(pd.concat(overall), pd.concat(detail), output / "figures")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--output-dir", type=Path)
    args = parser.parse_args()
    review_cross_panel(args.root, args.output_dir or args.root / "results/cross_panel_review")
