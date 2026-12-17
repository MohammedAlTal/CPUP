"""Score the frozen equal-budget panels on the original RNA cell and control partitions."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from ..cross_panel_inputs.audit_pair_views import audit_pair_views
from ..cross_panel_inputs.parent_scores import parent_scores
from ..cross_panel_inputs.selected_cells import selected_cells
from ..family_inputs.control_genes import GEO
from ..knockdown_replication.knockdown_lanes import knockdown_lanes
from ..program_ablation.matched_cpm import matched_cpm
from ..response_half_mask import response_half_mask

MARKERS_SHA256 = "3817127055e8db6565d444c7299d7ff804a509c5767a7e3cf13ee1af564cf426"


def measure_assays(root, dataset, register, output, archive=GEO):
    """Pool whitelisted counts for the 91 marker genes and verify original scores and barcode hashes."""
    if sha256(register.read_bytes()).hexdigest() != MARKERS_SHA256:
        raise ValueError("The control-only marker register differs from the rotation freeze.")
    markers = pd.read_csv(register)
    panels = markers.panel.drop_duplicates().to_numpy(dtype=str)
    labels = markers[["panel", "score_index", "program"]].drop_duplicates()
    order = pd.MultiIndex.from_product([panels, [0, 1]], names=["panel", "score_index"])
    score_names = labels.set_index(["panel", "score_index"]).loc[order, "program"].to_numpy(dtype=str).reshape(-1, 2)
    weights = markers.pivot(index="stable_gene_id", columns=["panel", "score_index"], values="weight").fillna(0)
    weights = weights.loc[:, order]
    seed = {"norman": 4480, "wessels": 4500}[dataset]
    old_path = root / "results/cross_panel_inputs" / f"{dataset}.npz"
    with np.load(old_path, allow_pickle=False) as old:
        outputs = {key: old[key] for key in ["pair_ids", "targets", "target_a", "target_b", "folds"]}
        center = pd.Index(old["programs"]).get_indexer(score_names[0])
        archived = {"targets": outputs["targets"], "full_anchor": old["full_single"][:, center],
                    "half_anchor": np.take(old["half_single"], center, axis=-1)}
        original_double = np.take(old["half_double"][0], center, axis=-1)
        original_sizes = old["half_double_cells"][0]
        np.testing.assert_array_equal(old["centers"], score_names[0])
        if old["seeds"][0] != seed or min(center) < 0:
            raise ValueError("Invalid reference assay or cell partition.")
    cells, counts, pairs = selected_cells(root, dataset, archive, weights.index)
    pairs = pairs.loc[outputs["pair_ids"]]
    np.testing.assert_array_equal(outputs["folds"], pairs.development_fold)
    weight_array = weights.to_numpy()
    full, halves, parent_error = parent_scores(cells, counts, weight_array[:, :2], weight_array, archived)
    strata = ["condition_role", "condition", "gemgroup"] if dataset == "norman" else [
        "condition_role", "condition", "construct", "gemgroup"]
    blocks = list(cells.groupby(strata, sort=True).indices.values())
    first = response_half_mask(len(cells), blocks, seed)
    audit = pd.DataFrame(audit_pair_views(cells, first, ~first, dataset, "half", seed))
    old_audit = pd.read_csv(root / "results/cross_panel_inputs" / f"{dataset}-partitions.csv")
    old_audit = old_audit.loc[old_audit.seed.eq(seed) & old_audit.view.eq("half")]
    pd.testing.assert_frame_equal(audit.reset_index(drop=True), old_audit.reset_index(drop=True))
    double, sizes = [], []
    for side in [first, ~first]:
        pooled = knockdown_lanes(cells, counts, weights.index, side)
        actual, reference = matched_cpm(pooled, list(weights.index), "development", "D_control")
        shifts = np.log2(actual.loc[pairs.index] + .05) - np.log2(reference.loc[pairs.index] + .05)
        double.append(shifts.to_numpy() @ weight_array)
        counts_by_pair = cells.loc[side & cells.condition_role.eq("development")].groupby("condition").size()
        sizes.append(counts_by_pair.loc[pairs.index].to_numpy())
    double = np.stack(double)
    sizes = np.stack(sizes)
    np.testing.assert_array_equal(sizes, original_sizes)
    double_error = np.max(np.abs(double[:, :, :2] - original_double))
    if double_error > 1e-10:
        raise ValueError(f"The raw-count central assay differs from the original half RNA: {double_error}.")
    outputs.update({"panels": panels, "score_names": score_names,
                    "full_single": full.reshape(len(full), len(panels), 2),
                    "half_single": halves.reshape(10, 2, len(full), len(panels), 2),
                    "half_double": double.reshape(2, len(pairs), len(panels), 2),
                    "half_double_cells": sizes})
    output.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output) as scratch:
        stage = Path(scratch)
        np.savez_compressed(stage / f"{dataset}.npz", **outputs)
        audit.to_csv(stage / f"{dataset}-cell-audit.csv", index=False)
        metadata = dict(dataset=dataset, development_pairs=len(pairs), panels=len(panels),
                        distinct_gene_ids=len(weights), primary_seed=seed, original_parent_max_error=parent_error,
                        original_double_max_error=float(double_error), marker_register_sha256=MARKERS_SHA256,
                        reference_inputs_sha256=sha256(old_path.read_bytes()).hexdigest(),
                        output_sha256={p.name: sha256(p.read_bytes()).hexdigest() for p in stage.iterdir()})
        (stage / f"{dataset}-receipt.json").write_text(json.dumps(metadata, indent=2) + "\n")
        for filename in [*metadata["output_sha256"], f"{dataset}-receipt.json"]:
            (stage / filename).replace(output / filename)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--dataset", choices=["norman", "wessels"], required=True)
    cli.add_argument("--root", type=Path, default=Path.cwd())
    cli.add_argument("--register", type=Path)
    cli.add_argument("--output-dir", type=Path)
    cli.add_argument("--wessels-geo", type=Path, default=GEO)
    args = cli.parse_args()
    with threadpool_limits(limits=2):
        measure_assays(args.root, args.dataset, args.register or args.root / "results/rotation_inputs/assay-markers.csv",
                       args.output_dir or args.root / "results/rotation_inputs", args.wessels_geo)
