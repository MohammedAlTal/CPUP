"""Measure how shuffling the same marker pool changes within-panel response correlations."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

from ..grouping_control.grouping_priorities import grouping_priorities
from ..grouping_control.selected_gene_maps import selected_gene_maps
from ..random_family_features.parent_shifts import parent_shifts


def check_grouping_coherence(root, output_dir):
    """Compare training-single gene correlations and verify the pooled score across all assignments."""
    root, output_dir = Path(root), Path(output_dir)
    with np.load(root / "results/random_family_inputs/norman.npz", allow_pickle=False) as data:
        genes, targets = data["genes"], data["targets"]
        shifts = parent_shifts(data)[0].copy()
    np.testing.assert_array_equal(genes, np.sort(genes))
    members = pd.read_csv(root / "results/target_holdout/memberships.csv.gz")
    folds = members.dropna(subset=["held_target"]).groupby("held_target", sort=True)
    if len(folds) != 70 or len(targets) != 105 or len(genes) != 7089:
        raise ValueError("Expected the original Norman whole-target marker pool.")
    priorities = grouping_priorities(len(genes))
    left, right = np.triu_indices(10, k=1)
    per_fold, max_pooled_difference = [], 0.
    for held, fold in folds:
        train = targets != held
        expected_hash = hashlib.sha256("\n".join(targets[train]).encode()).hexdigest()
        if train.sum() != 104 or not fold.training_targets_sha256.eq(expected_hash).all():
            raise ValueError(f"Training-target mismatch for {held}.")
        fold = fold.sort_values(["panel", "marker_rank"])
        np.testing.assert_array_equal(genes[fold.gene_index], fold.stable_gene_id)
        slots = fold.gene_index.to_numpy().reshape(7, 10)
        selected, maps = selected_gene_maps(slots, priorities)
        assignment = maps[:, np.searchsorted(selected, slots)]
        genes_by_target = shifts[:, selected].T
        pooled = genes_by_target[assignment].mean(axis=2).mean(axis=1)
        disagreement = np.max(np.abs(pooled - genes_by_target.mean(axis=0)))
        max_pooled_difference = max(max_pooled_difference, float(disagreement))
        if disagreement > 1e-12:
            raise ValueError(f"Shuffling changed the pooled 70-gene score for {held}.")
        correlations = np.corrcoef(genes_by_target[:, train])
        if not np.isfinite(correlations).all():
            raise ValueError(f"A selected gene has undefined response correlation in {held}.")
        within = correlations[assignment[:, :, left], assignment[:, :, right]].mean(axis=(1, 2))
        per_fold.append(within)
    means = np.stack(per_fold).mean(axis=0)
    if means.shape != (500,):
        raise ValueError("Expected one biological and 499 shuffled assignments.")
    output_dir.mkdir(parents=True, exist_ok=True)
    pd.DataFrame({"draw": np.arange(500), "within_panel_pearson_r": means}).to_csv(
        output_dir / "coherence-by-draw.csv", index=False, float_format="%.12g")
    audit = dict(held_targets=len(per_fold), training_singles_per_target=104, panels_per_target=7,
                 markers_per_panel=10, paired_correlations_per_fold=7 * len(left),
                 biological_within_panel_r=float(means[0]), shuffled_mean_within_panel_r=float(means[1:].mean()),
                 shuffled_q025=float(np.quantile(means[1:], .025)), shuffled_q975=float(np.quantile(means[1:], .975)),
                 max_pooled_score_difference=max_pooled_difference)
    (output_dir / "coherence-check.json").write_text(json.dumps(audit, indent=2) + "\n")
    return audit


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--output-dir", type=Path)
    args = parser.parse_args()
    check_grouping_coherence(args.root, args.output_dir or args.root / "results/grouping_review")
