"""Measure four signed Norman program residuals per half for the ten frozen random partitions."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import h5py
import numpy as np
import pandas as pd

from ..program_ablation.allowed_cells import allowed_cells
from ..program_ablation.selected_lane_counts import selected_lane_counts
from .half_input_receipts import half_input_receipts
from .partition_cells import GROUPS, SEEDS, partition_cells
from .score_cell_half import score_cell_half


def main():
    """Pool only whitelisted Norman cells and score every event with independent parent and control RNA."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--norman-h5ad", type=Path)
    parser.add_argument("--output-dir", type=Path)
    args = parser.parse_args()
    root = args.root
    output = args.output_dir or root / "results/program_repeatability"
    scale_manifest, split_manifest, inputs = half_input_receipts(root)
    release = scale_manifest["selected_rna"]
    cells, pairs = allowed_cells(root)
    pairs = pairs[["pair_id", "target_a", "target_b", "development_fold", "n_cells"]]
    cells, partition_receipts = partition_cells(cells, release["selected_cells"], split_manifest["partition"])
    registry = root / "results/shared_panel_freeze"
    markers = pd.read_csv(registry / "markers.csv")
    endpoints = pd.read_csv(registry / "endpoints.csv").query("role == 'primary'")
    # Keep all 808 markers until the recombined counts can be compared with the frozen archive.
    source = args.norman_h5ad or root / "data/h5ad/norman_2019_raw.h5ad"
    with h5py.File(source, "r") as handle:
        pooled = selected_lane_counts(handle, cells, markers, partition_column="split_pattern")
    full = pooled.drop(columns="split_pattern").groupby(GROUPS, sort=True, as_index=False).sum()
    pooled_digest = sha256(full.to_csv(index=False).encode()).hexdigest()
    if pooled_digest != release["condition_lane_counts_sha256"]:
        raise ValueError("Recombined lane counts or full library totals differ from the original release.")
    markers = markers.loc[markers.program_id.isin(endpoints.program_id)]
    genes = sorted(markers.stable_gene_id.unique())
    counts = pooled[[*GROUPS, "library_umis", *genes]]
    patterns = pooled.split_pattern.to_numpy()
    published = pd.read_csv(root / "results/addition_scales/program-forecasts.csv", float_precision="round_trip")
    scales = published[["program_id", "log_scale", "cpm_scale"]].drop_duplicates().set_index(
        "program_id", verify_integrity=True)
    previous = pd.read_csv(root / "results/program_errors/robustness/half-scores.csv").query("role == 'primary'")
    keys = ["pair_id", "program_id", "development_fold"]
    previous = previous.set_index(keys, verify_integrity=True).sort_index()
    residual_cols = [f"{model}_on_{space}_residual" for space in ("log", "cpm") for model in ("log", "linear")]
    columns = [*keys, "seed", "half", *residual_cols, "negative_log_markers", "negative_linear_markers"]
    native_cols = [*keys, "seed", "half", "observed_log", "log_null_log", "linear_null_log",
                   "observed_cpm", "log_null_cpm", "linear_null_cpm", "log_scale", "cpm_scale"]
    records, native, checks = [], [], {}
    for bit, seed in enumerate(SEEDS):
        first = (patterns & (1 << bit)) != 0
        for half, keep in (("A", first), ("B", ~first)):
            lanes = counts.loc[keep].groupby(GROUPS, sort=True, as_index=False).sum()
            scores = score_cell_half(lanes, markers, endpoints, pairs, scales).assign(seed=seed, half=half)
            if seed == 4480:
                native.append(scores[native_cols])
                aligned = scores.set_index(keys, verify_integrity=True).sort_index()
                pd.testing.assert_index_equal(aligned.index, previous.index)
                # The older archive used the unconstrained log rule. Physical flooring can change a half's forecast.
                raw_log_residual = (aligned.observed_log - aligned.unbounded_log_null_log) / aligned.log_scale
                delta = raw_log_residual - previous[f"departure_{half}"]
                np.testing.assert_allclose(delta, 0, atol=1e-10, rtol=0)
                checks[half] = {"max_abs_difference_prior_unbounded_log_residual": float(delta.abs().max()),
                                "physical_log_floor_affected_observations": int(aligned.negative_log_markers.gt(0).sum())}
            records.append(scores[columns])
        print(f"Scored both halves of seed {seed}.", flush=True)
    output.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output) as tmp:
        stage = Path(tmp)
        tables = {"half-residuals.csv.gz": pd.concat(records, ignore_index=True),
                  "half-measurements.csv.gz": pd.concat(native, ignore_index=True)}
        for name, table in tables.items():
            table.to_csv(stage/name, index=False, float_format="%.17g",
                         compression={"method": "gzip", "compresslevel": 6, "mtime": 0})
        manifest = {"protocol_commit": "8b20fc0964869c86d42c93e7dee64b5e22afbfdb", "input_sha256": inputs,
                    "scope": "Norman: 104 development double conditions, 105 single conditions, independent S/D controls.",
                    "programs": len(endpoints), "markers": len(genes), "seeds": list(SEEDS),
                    "half_assignment": "Sort barcodes then apply response_half_mask within condition role, condition and lane.",
                    "halves": partition_receipts, "recombined_condition_lane_counts_sha256": pooled_digest,
                    "seed_4480_verification": checks, "residual_units": "Original full single-response scales in each readout.",
                    "boundary": "Floor each negative predicted marker CPM at zero before program aggregation.",
                    "n_half_observations": len(tables["half-residuals.csv.gz"]),
                    "output_sha256": {name: sha256((stage/name).read_bytes()).hexdigest() for name in tables}}
        (stage/"half-manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
        for name in [*tables, "half-manifest.json"]:
            (stage/name).replace(output/name)


if __name__ == "__main__":
    main()
