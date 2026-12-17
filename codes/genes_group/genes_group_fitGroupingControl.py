"""Replay Norman whole-target ridge with equal-size redistributions of fixed selected genes."""
import argparse
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from ..random_family_features.parent_shifts import parent_shifts
from ..target_holdout.matched_panel_scores import matched_panel_scores
from ..target_holdout.predict_ridge_scope import predict_ridge_scope
from .grouping_priorities import grouping_priorities
from .selected_gene_maps import selected_gene_maps


def fit_grouping_control(root, output_dir):
    """Fit every shuffled grouping in each archived held-target scope and verify the biological replay."""
    root, output_dir = Path(root), Path(output_dir)
    frozen = root / "results/target_holdout"
    memberships = pd.read_csv(frozen / "memberships.csv.gz")
    memberships = memberships.loc[memberships.held_target.notna()]
    with np.load(root / "results/family_inputs/norman.npz", allow_pickle=False) as data:
        targets, pa, pb, folds, programs, anchors, outcomes = [
            data[key] for key in ("targets", "target_a", "target_b", "folds", "anchor_ids", "full_anchor", "dev_anchor")]
    with np.load(root / "results/random_family_inputs/norman.npz", allow_pickle=False) as data:
        genes = data["genes"].astype(str)
        np.testing.assert_array_equal(data["targets"], targets)
        shifts = parent_shifts(data)[0].copy()
    if (len(genes) != 7089 or not np.array_equal(genes, np.unique(genes)) or len(targets) != 105
            or len(set(targets)) != 105 or outcomes.shape != (104, 32) or len(set(programs)) != 32):
        raise ValueError("Unexpected eligible gene, target, development-pair or RNA program axis.")

    with np.load(frozen / "held-errors.npz", allow_pickle=False) as original:
        axes = {key: original[key] for key in ("target_a", "target_b", "development_fold", "held_target", "programs", "draws")}
        baseline = original["losses"][0]
        biological_prediction = original["biological_prediction"]
        scale = original["scale"]
        truth = original["truth"]
    np.testing.assert_array_equal(axes["draws"], np.arange(500))
    np.testing.assert_array_equal(axes["programs"], programs)
    scopes = np.unique(axes["held_target"])
    if (len(scopes) != 70 or set(scopes) != set(memberships.held_target) or set(scopes) != set(pa) | set(pb)
            or baseline.shape != (208, 32)):
        raise ValueError("Expected the same 70 target scopes, 208 predictions and 32 programs.")
    priorities = grouping_priorities(len(genes))
    parents = pd.Index(targets).get_indexer(pa), pd.Index(targets).get_indexer(pb)
    if min(parents[0].min(), parents[1].min()) < 0:
        raise ValueError("A parent is missing from the registered single-target axis.")
    losses = np.full((500, *baseline.shape), np.nan)
    max_prediction_difference = 0.
    with threadpool_limits(limits=1):
        for held, members in memberships.groupby("held_target", sort=True):
            members = members.sort_values(["panel", "stable_gene_id"])
            kept = targets != held
            discovery_hash = hashlib.sha256("\n".join(targets[kept]).encode()).hexdigest()
            sizes = members.groupby("panel").size().to_numpy()
            if (not np.array_equal(sizes, np.full(7, 10)) or not members.scope.eq(held).all()
                    or not members.n_discovery_singles.eq(104).all()
                    or not members.training_targets_sha256.eq(discovery_hash).all()):
                raise ValueError(f"Frozen discovery scope or panel size disagrees for {held}.")
            slots = members.gene_index.to_numpy().reshape(7, 10)
            np.testing.assert_array_equal(genes[slots.ravel()], members.stable_gene_id)
            selected, maps = selected_gene_maps(slots, priorities)
            local = members.assign(gene_index=np.searchsorted(selected, slots.ravel()))
            panels = matched_panel_scores(shifts[:, selected], local, maps)
            test = (pa == held) | (pb == held)
            dest = axes["held_target"] == held
            for label, values in (("target_a", pa), ("target_b", pb), ("development_fold", folds)):
                np.testing.assert_array_equal(axes[label][dest], values[test])
            np.testing.assert_array_equal(truth[dest], outcomes[test])
            scales = np.maximum(.05, np.sqrt((anchors[kept] ** 2).mean(axis=0)))
            np.testing.assert_allclose(scale[dest], np.broadcast_to(scales, scale[dest].shape), rtol=0, atol=1e-13)
            predicted, _, _ = predict_ridge_scope(anchors, panels, parents, ~test, test, outcomes[~test], scales)
            np.testing.assert_allclose(predicted[0], biological_prediction[dest], rtol=1e-10, atol=1e-11)
            max_prediction_difference = max(max_prediction_difference, np.max(np.abs(predicted[0] - biological_prediction[dest])))
            losses[:, dest] = np.abs(predicted - outcomes[test]) / scales

    np.testing.assert_allclose(losses[0], baseline, rtol=1e-10, atol=1e-11)
    if not np.isfinite(losses).all():
        raise ValueError("A registered draw, held-target case or program has no finite error.")
    receipt = {"held_targets": len(scopes), "development_pairs": len(folds), "prediction_contexts": len(baseline),
               "programs": len(programs), "panels_per_fold": 7, "genes_per_panel": 10,
               "selected_genes_per_fold": 70, "random_draws": 499, "identity_draw": 0,
               "random_seed_entropy": [4480, 20261216], "seed_draw_indices": [1, 499],
               "gene_axis": "stable gene ID, sorted", "shuffle": "gene priority sampled once per draw and shared across folds",
               "priority_bank_sha256_le_int32": hashlib.sha256(priorities.tobytes()).hexdigest(),
               "max_biological_prediction_difference": float(max_prediction_difference),
               "max_biological_loss_difference": float(np.max(np.abs(losses[0] - baseline)))}
    output_dir.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output_dir) as temporary:
        stage = Path(temporary)
        np.savez_compressed(stage / "grouping-errors.npz", losses=losses, **axes)
        (stage / "grouping-manifest.json").write_text(json.dumps(receipt, indent=2) + "\n")
        for item in stage.iterdir():
            item.replace(output_dir / item.name)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    fit_grouping_control(args.root, args.output_dir)
