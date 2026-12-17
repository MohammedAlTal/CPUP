"""Compare the two registered gene selectors on whole-target Wessels double knockdowns."""
import argparse
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from ..grouping_control.grouping_priorities import grouping_priorities
from ..random_family_features.eligible_genes import eligible_genes
from ..random_family_features.parent_shifts import parent_shifts
from ..target_holdout.discover_coresponse import discover_coresponse
from ..target_holdout.predict_ridge_scope import predict_ridge_scope
from .shuffled_pool_profiles import shuffled_pool_profiles
from .variance_markers import variance_markers


def fit_wessels_selection(root, output_dir):
    """Select genes without each held single, train on nonincident pairs, and score both pools."""
    root, output_dir = Path(root), Path(output_dir)
    results = root / "results"
    qc = eligible_genes(root, "wessels")
    genes = qc.index.to_numpy(dtype=str)
    symbols = qc.wessels_symbol.to_numpy()
    with np.load(results / "random_family_inputs/wessels.npz", allow_pickle=False) as data:
        np.testing.assert_array_equal(genes, data["genes"])
        targets = data["targets"]
        shifts = parent_shifts(data)[0].copy()
    pairs = pd.read_csv(results / "wessels_freeze/pairs.csv")
    with np.load(results / "family_inputs/wessels.npz", allow_pickle=False) as data:
        np.testing.assert_array_equal(targets, data["targets"])
        for key, column in (("target_a", "target_a"), ("target_b", "target_b"), ("folds", "development_fold")):
            np.testing.assert_array_equal(data[key], pairs[column])
        anchors, programs, outcomes = (data[key] for key in ("full_anchor", "anchor_ids", "dev_anchor"))
    pa, pb = (pairs[key].to_numpy(dtype=str) for key in ("target_a", "target_b"))
    held_targets = np.union1d(pa, pb)
    if (len(genes) != 7089 or len(np.unique(targets)) != 26 or len(held_targets) != 24
            or shifts.shape != (26, 7089) or anchors.shape != (26, 32) or outcomes.shape != (136, 32)
            or len(np.unique(programs)) != 32 or not (pa < pb).all()
            or pairs.duplicated(["target_a", "target_b"]).any()):
        raise ValueError("Unexpected Wessels pair, target, program or candidate-gene axis.")
    parents = pd.Index(targets).get_indexer(pa), pd.Index(targets).get_indexer(pb)
    if min(a.min() for a in parents) < 0:
        raise ValueError("A frozen pair parent lacks a single-target profile.")
    draws = np.arange(1, 500)
    priorities = grouping_priorities(len(genes))
    priority_hash = hashlib.sha256(priorities.tobytes()).hexdigest()
    norman_receipt = json.loads((results / "selection_control/selection-manifest.json").read_text())
    if priority_hash != norman_receipt["priority_bank_sha256_le_int32"]:
        raise ValueError("The shuffle bank differs from Norman.")
    n_contexts = 2 * len(pairs)
    case_indices = np.concatenate([np.flatnonzero((pa == held) | (pb == held)) for held in held_targets])
    case_targets = np.repeat(held_targets, [np.count_nonzero((pa == h) | (pb == h)) for h in held_targets])
    np.testing.assert_array_equal(np.bincount(case_indices), np.full(len(pairs), 2))
    shape = (len(draws), n_contexts, len(programs))
    losses = {rule: np.full(shape, np.nan) for rule in ("variance", "center")}
    variance_rows, center_rows, overlap_rows = [], [], []
    with threadpool_limits(limits=1):
        for held in held_targets:
            keep_single = targets != held
            test = (pa == held) | (pb == held)
            dest = case_targets == held
            train_parents = np.unique(np.concatenate([idx[~test] for idx in parents]))
            if held in targets[train_parents] or keep_single.sum() != 25:
                raise ValueError(f"Whole-target exclusion failed for {held}.")
            discovery = shifts[keep_single]
            ranked, variances = variance_markers(discovery, genes)
            centers = discover_coresponse(discovery, genes)
            counts = centers.groupby("panel").size().to_numpy()
            if not np.array_equal(counts, np.full(7, 10)) or centers.gene_index.nunique() != 70:
                raise ValueError(f"{held} lacks seven disjoint ten-gene center panels.")
            center_indices = centers.gene_index.to_numpy()
            shared = np.isin(ranked, center_indices)
            n_shared = int(shared.sum())
            discovery_hash = hashlib.sha256("\n".join(targets[keep_single]).encode()).hexdigest()
            variance_rows.append(pd.DataFrame({
                "held_target": held, "marker_rank": np.arange(1, 71), "gene_index": ranked,
                "stable_gene_id": genes[ranked], "symbol": symbols[ranked],
                "single_shift_variance": variances[ranked], "also_center": shared,
            }))
            center_rows.append(centers.assign(held_target=held, symbol=symbols[center_indices],
                                              also_variance=np.isin(center_indices, ranked)))
            overlap_rows.append(dict(held_target=held, n_training_singles=int(keep_single.sum()),
                                     n_training_pairs=int((~test).sum()), n_incident_pairs=int(test.sum()),
                                     n_training_parents=len(train_parents), n_variance=len(ranked),
                                     n_center=len(centers), n_shared=n_shared, jaccard=n_shared / (140 - n_shared),
                                     training_targets_sha256=discovery_hash))
            scale = np.maximum(.05, np.sqrt(np.mean(anchors[keep_single] ** 2, axis=0)))
            for rule, selected in (("variance", ranked), ("center", center_indices)):
                panels = shuffled_pool_profiles(shifts, selected, priorities)
                pred, _, _ = predict_ridge_scope(anchors, panels, parents, ~test, test, outcomes[~test], scale)
                losses[rule][:, dest] = np.abs(pred - outcomes[test]) / scale
    if not all(np.isfinite(data).all() for data in losses.values()):
        raise ValueError("A Wessels forecast is missing or nonfinite.")
    receipt = dict(screen="wessels", development_pairs=len(pairs), held_targets=len(held_targets),
                   prediction_contexts=n_contexts, single_targets=len(targets), discovery_singles_per_split=25,
                   programs=len(programs), eligible_genes=len(genes), selected_genes_per_rule=70,
                   random_draws=len(draws), panels_per_partition=7, genes_per_panel=10,
                   priority_bank_sha256_le_int32=priority_hash, center_kmeans_seed=4480, center_kmeans_n_init=10,
                   variance_ddof=0, variance_tie_break="ascending stable gene ID", center_candidate_count=500,
                   family_components=3, ridge_penalty=0.1, guide_orders="pooled within each frozen pair",
                   folds="one held parent target per split; five original pair-fold labels retained as metadata",
                   scale="RMS of allowed single-target shifts per program, floor 0.05",
                   source_pairs_sha256=hashlib.sha256((results / "wessels_freeze/pairs.csv").read_bytes()).hexdigest())
    output_dir.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output_dir) as temporary:
        stage = Path(temporary)
        np.savez_compressed(stage / "selection-errors.npz", center_losses=losses["center"],
                            variance_losses=losses["variance"], held_target=case_targets, target_a=pa[case_indices],
                            target_b=pb[case_indices], development_fold=pairs.development_fold.to_numpy()[case_indices],
                            draws=draws, programs=programs)
        for name, records in (("variance", variance_rows), ("center", center_rows)):
            pd.concat(records, ignore_index=True).to_csv(stage / f"{name}-markers.csv.gz", index=False,
                                                          compression={"method": "gzip", "mtime": 0})
        pd.DataFrame(overlap_rows).to_csv(stage / "fold-overlap.csv", index=False)
        (stage / "selection-manifest.json").write_text(json.dumps(receipt, indent=2) + "\n")
        for path in stage.iterdir():
            path.replace(output_dir / path.name)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    fit_wessels_selection(args.root, args.output_dir)
