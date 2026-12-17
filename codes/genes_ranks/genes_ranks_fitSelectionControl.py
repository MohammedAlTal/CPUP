"""Fit shuffled variance-selected genes and replay shuffled cluster-center genes on Norman."""
import argparse
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from ..grouping_control.fit_grouping_control import fit_grouping_control
from ..grouping_control.grouping_priorities import grouping_priorities
from ..random_family_features.eligible_genes import eligible_genes
from ..random_family_features.parent_shifts import parent_shifts
from ..target_holdout.predict_ridge_scope import predict_ridge_scope
from .shuffled_pool_profiles import shuffled_pool_profiles
from .variance_markers import variance_markers
from .verify_center_draws import verify_center_draws


def fit_selection_control(root, output_dir):
    """Refit both gene pools on the registered target splits and save the paired errors."""
    root, output_dir = Path(root), Path(output_dir)
    frozen = root / "results/target_holdout"
    qc = eligible_genes(root, "norman")
    genes = qc.index.to_numpy(dtype=str)
    with np.load(root / "results/random_family_inputs/norman.npz", allow_pickle=False) as data:
        np.testing.assert_array_equal(genes, data["genes"])
        targets = data["targets"]
        shifts = parent_shifts(data)[0].copy()
    with np.load(root / "results/family_inputs/norman.npz", allow_pickle=False) as data:
        np.testing.assert_array_equal(targets, data["targets"])
        pa, pb, folds, programs, anchors, outcomes = [data[k] for k in (
            "target_a", "target_b", "folds", "anchor_ids", "full_anchor", "dev_anchor")]
    center_members = pd.read_csv(frozen / "memberships.csv.gz").dropna(subset=["held_target"])
    splits = pd.read_csv(frozen / "training-scopes.csv").query("development_fold == 0").set_index(
        "scope", verify_integrity=True)
    with np.load(frozen / "held-errors.npz", allow_pickle=False) as data:
        axes = {k: data[k] for k in ("target_a", "target_b", "development_fold", "held_target", "programs")}
        frozen_scales = data["scale"]
    np.testing.assert_array_equal(axes["programs"], programs)
    if (len(genes) != 7089 or shifts.shape != (105, 7089) or anchors.shape != (105, 32)
            or outcomes.shape != (104, 32) or len(np.unique(targets)) != 105
            or set(splits.index) != set(pa) | set(pb) or len(splits) != 70):
        raise ValueError("The frozen Norman gene, target, pair or RNA program axis differs.")
    parents = pd.Index(targets).get_indexer(pa), pd.Index(targets).get_indexer(pb)
    if min(x.min() for x in parents) < 0:
        raise ValueError("A parent is absent from the registered single-activation axis.")
    draws = np.arange(1, 500)
    priorities = grouping_priorities(len(genes))
    priority_hash = hashlib.sha256(priorities.tobytes()).hexdigest()
    prior = json.loads((root / "results/grouping_control/grouping-manifest.json").read_text())
    if priority_hash != prior["priority_bank_sha256_le_int32"]:
        raise ValueError("Gene-level grouping priorities differ from the registered shuffle bank.")
    variance_losses = np.full((len(draws), 208, len(programs)), np.nan)
    markers, overlaps = [], []
    with threadpool_limits(limits=1):
        for held, centers in center_members.groupby("held_target", sort=True):
            kept = targets != held
            test = (pa == held) | (pb == held)
            dest = axes["held_target"] == held
            if (kept.sum() != 104 or not test.any() or test.sum() != splits.loc[held, "n_test_pairs"]
                    or (~test).sum() != splits.loc[held, "n_training_pairs"]):
                raise ValueError(f"Unexpected discovery or model training split for {held}.")
            for key, values in (("target_a", pa), ("target_b", pb), ("development_fold", folds)):
                np.testing.assert_array_equal(axes[key][dest], values[test])
            training_hash = hashlib.sha256("\n".join(targets[kept]).encode()).hexdigest()
            if not centers.training_targets_sha256.eq(training_hash).all():
                raise ValueError(f"Cluster and variance discovery singles differ for {held}.")
            ranked, variances = variance_markers(shifts[kept], genes)
            center_indices = centers.gene_index.to_numpy()
            np.testing.assert_array_equal(genes[center_indices], centers.stable_gene_id)
            np.testing.assert_allclose(variances[center_indices], centers.single_shift_variance, rtol=1e-12, atol=1e-14)
            overlap = np.isin(ranked, center_indices)
            markers.append(pd.DataFrame(dict(held_target=held, marker_rank=np.arange(1, 71), gene_index=ranked,
                                             stable_gene_id=genes[ranked], symbol=qc.norman_symbol.to_numpy()[ranked],
                                             single_shift_variance=variances[ranked], also_center=overlap)))
            n_shared = int(overlap.sum())
            overlaps.append(dict(held_target=held, n_training_singles=int(kept.sum()), n_training_pairs=int((~test).sum()),
                                 n_incident_pairs=int(test.sum()), n_variance=len(ranked), n_center=len(center_indices),
                                 n_shared=n_shared, jaccard=n_shared / len(np.union1d(ranked, center_indices)),
                                 training_targets_sha256=training_hash))
            panels = shuffled_pool_profiles(shifts, ranked, priorities)
            scales = np.maximum(.05, np.sqrt((anchors[kept] ** 2).mean(axis=0)))
            np.testing.assert_allclose(frozen_scales[dest], np.broadcast_to(scales, frozen_scales[dest].shape),
                                       rtol=0, atol=1e-13)
            predicted, _, _ = predict_ridge_scope(anchors, panels, parents, ~test, test, outcomes[~test], scales)
            variance_losses[:, dest] = np.abs(predicted - outcomes[test]) / scales
    if not np.isfinite(variance_losses).all():
        raise ValueError("Missing variance-selected predictions.")
    output_dir.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output_dir) as temporary:
        stage = Path(temporary)
        center_dir = stage / "center-replay"
        fit_grouping_control(root, center_dir)
        with np.load(center_dir / "grouping-errors.npz", allow_pickle=False) as center:
            for key, values in axes.items():
                np.testing.assert_array_equal(center[key], values)
            np.testing.assert_array_equal(center["draws"][1:], draws)
            center_losses = center["losses"][1:]
        difference = verify_center_draws(root, center_losses, axes["held_target"], draws)
        receipt = dict(screen="norman", development_pairs=104, held_targets=len(splits), prediction_contexts=208,
                       programs=len(programs), eligible_genes=len(genes), discovery_singles_per_split=104,
                       selected_genes_per_rule=70, panels_per_partition=7, genes_per_panel=10, random_draws=len(draws),
                       variance_ddof=0, variance_tie_break="ascending stable gene ID",
                       priority_bank_sha256_le_int32=priority_hash,
                       first_draw=int(draws[0]), last_draw=int(draws[-1]), identity_draw_in_comparison=False,
                       center_replay="fit_grouping_control", center_replay_draws_verified=len(draws),
                       max_abs_center_replay_draw_mae_difference=difference)
        np.savez_compressed(stage / "selection-errors.npz", variance_losses=variance_losses,
                            center_losses=center_losses, draws=draws, **axes)
        pd.concat(markers, ignore_index=True).to_csv(stage / "variance-markers.csv.gz", index=False,
                                                     compression={"method": "gzip", "mtime": 0})
        pd.DataFrame(overlaps).to_csv(stage / "fold-overlap.csv", index=False)
        (stage / "selection-manifest.json").write_text(json.dumps(receipt, indent=2) + "\n")
        for name in ("selection-errors.npz", "variance-markers.csv.gz", "fold-overlap.csv", "selection-manifest.json"):
            (stage / name).replace(output_dir / name)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", default=Path.cwd(), type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    args = parser.parse_args()
    fit_selection_control(args.root, args.output_dir)
