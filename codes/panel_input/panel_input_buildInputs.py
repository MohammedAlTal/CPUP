"""Build gene-disjoint observed and hidden panel measurements for the development double perturbations."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from ..family_inputs.condition_shifts import condition_shifts
from ..family_inputs.control_genes import GEO
from .marker_design import CENTERS, marker_design
from .parent_scores import parent_scores
from .paired_partitions import paired_partitions
from .selected_cells import selected_cells


def build_inputs(root, dataset, archive, output):
    """Measure both directions of ten archived cell partitions and the first-seed sensitivity views."""
    prior = root / "results/family_inputs" / (dataset + ".npz")
    required = ["anchor_ids", "targets", "target_a", "target_b", "folds", "full_anchor", "half_anchor", "dev_anchor"]
    with np.load(prior, allow_pickle=False) as handle:
        data = {k: handle[k] for k in required}
    programs = data["anchor_ids"].tolist()
    register, original, weights = marker_design(root, programs)
    genes = original.index
    cells, counts, pairs = selected_cells(root, dataset, archive, genes)
    pair_ids = np.char.add(np.char.add(data["target_a"], "+"), data["target_b"])
    pairs = pairs.loc[pair_ids]
    np.testing.assert_array_equal(pairs.development_fold, data["folds"])
    np.testing.assert_array_equal(cells.loc[cells.condition_role.eq("development")].groupby("condition").size().loc[pair_ids], pairs.n_cells)
    full, halves, parent_error = parent_scores(cells, counts, original.to_numpy(), weights.to_numpy(), data)
    pooled_keys, gene_pooled = condition_shifts(cells, counts, np.ones(len(cells), dtype=bool), "development", "D_control")
    np.testing.assert_array_equal(pooled_keys, pair_ids)
    pooled_error = float(np.max(np.abs(data["dev_anchor"] - gene_pooled @ original.to_numpy())))
    if pooled_error > 1e-10:
        raise ValueError("Full archived RNA measurements do not match raw pooled counts.")
    arrays = {k:data[k] for k in ["targets","target_a","target_b","folds"]}
    arrays.update({"programs":np.array(programs), "centers":np.array(CENTERS), "pair_ids":pair_ids,
                   "full_single":full, "half_single":halves})
    scales = np.maximum(.05, np.sqrt((data["full_anchor"]**2).mean(axis=0)))
    measurements, audits, max_residual_error, n_checked = paired_partitions(
        root, dataset, cells, counts, pairs, original, weights, scales)
    arrays.update(measurements)
    if dataset == "norman":
        legacy = pd.read_csv(root / "results/program_repeatability/half-measurements.csv.gz")
        unchanged = register.groupby("program_id").retained.all().loc[programs].to_numpy()
        for i, side in enumerate(["A", "B"]):
            matrix = legacy.loc[legacy.half.eq(side)].pivot(index="pair_id", columns="program_id", values="observed_log")
            actual = arrays["half_double"][0, i][:, unchanged]
            np.testing.assert_allclose(actual, matrix.loc[pair_ids, programs].to_numpy()[:, unchanged], atol=1e-11, rtol=0)
    output.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output) as temp:
        stage = Path(temp)
        np.savez_compressed(stage / (dataset+".npz"), **arrays)
        pd.DataFrame(audits).to_csv(stage / (dataset+"-partitions.csv"), index=False)
        register.to_csv(stage / "marker-design.csv", index=False)
        receipt = {"dataset":dataset, "development_pairs":len(pairs), "primary_seed":int(arrays["seeds"][0]),
                   "n_partition_seeds":len(arrays["seeds"]), "marker_ids":len(genes), "center_markers":13,
                   "max_disjoint_parent_error_vs_prior_scores":parent_error,
                   "max_unsplit_observed_error_vs_prior_scores":pooled_error,
                   "max_unmasked_residual_error_vs_prior_scores":max_residual_error,
                   "native_check_measurements":n_checked,
                   "output_sha256":{p.name:sha256(p.read_bytes()).hexdigest() for p in stage.iterdir()},
                   "prior_family_inputs_sha256":sha256(prior.read_bytes()).hexdigest(),
                   "protocol_commit":"2e24e39",
                   "protocol_sha256":sha256((root / "mkd/project/planning/models/cross-panel-protocol.md").read_bytes()).hexdigest()}
        (stage/(dataset+"-receipt.json")).write_text(json.dumps(receipt, indent=2)+"\n")
        for path in stage.iterdir():
            path.replace(output/path.name)
    print(f"{dataset}: {len(pairs)} pairs; largest residual replay error {max_residual_error:.3g}.", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--dataset", choices=["norman","wessels"], required=True)
    parser.add_argument("--wessels-geo", type=Path, default=GEO)
    parser.add_argument("--output-dir", type=Path)
    args = parser.parse_args()
    with threadpool_limits(limits=2):
        build_inputs(args.root, args.dataset, args.wessels_geo, args.output_dir or args.root / "results/cross_panel_inputs")
