"""Measure Wessels pooled, disjoint-cell and ordered-guide departures for the 32 registered RNA programs."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import h5py
import numpy as np
import pandas as pd

from ..addition_scales.condition_marker_cpm import condition_marker_cpm
from ..addition_scales.program_scale_forecasts import program_scale_forecasts
from .knockdown_cells import knockdown_cells
from .knockdown_lanes import knockdown_lanes
from .knockdown_marker_counts import knockdown_marker_counts
from .knockdown_partitions import knockdown_partitions
from .measurement_sources import measurement_sources


def main():
    """Pool lane-matched RNA and evaluate both marker-level additive rules for every permitted measurement."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--wessels-h5ad", type=Path)
    parser.add_argument("--wessels-geo", type=Path, default=Path.home() / "Library/Caches/cdse" /
                        "GSE213957_THP1-CaRPool-seq_and_GSE213957_HEX293FTstabRNA.tar.gz")
    parser.add_argument("--output-dir", type=Path)
    args = parser.parse_args()
    root = args.root.resolve()
    source = args.wessels_h5ad or root / "data/h5ad/WesselsSatija2023.h5ad"
    directory = args.output_dir or root / "results/knockdown_replication"
    inputs = measurement_sources(root, source, args.wessels_geo)
    pairs = pd.read_csv(root / "results/wessels_freeze/pairs.csv")
    pairs["pair_id"] = pairs.target_a + "+" + pairs.target_b
    register = root / "results/shared_panel_freeze"
    endpoints = pd.read_csv(register / "endpoints.csv").query("role == 'primary'")
    markers = pd.read_csv(register / "markers.csv").query("program_id in @endpoints.program_id")
    control = pd.read_csv(root / "results/wessels_singles/control-roles.csv")
    with h5py.File(source, "r") as handle:
        meta, support, order_counts = knockdown_cells(handle, pairs, control)
        cells, counts, genes = knockdown_marker_counts(handle, args.wessels_geo, meta, support.index, markers)
    pooled = knockdown_lanes(cells, counts, genes, np.ones(len(cells), dtype=bool))
    archive = condition_marker_cpm(pooled, sorted(genes))
    full, _ = program_scale_forecasts(archive, pairs, markers, endpoints)
    scales = full[["program_id", "log_scale", "cpm_scale"]].drop_duplicates().set_index("program_id", verify_integrity=True)
    keys = ["pair_id", "program_id", "development_fold"]
    values = []
    for space in ("log", "cpm"):
        for model in ("log", "linear"):
            field = f"{model}_on_{space}_residual"
            values.append(field)
            full[field] = (full["observed_" + space] - full[f"{model}_null_{space}"]) / full[space + "_scale"]
    if len(scales) != 32 or not np.isfinite(full[values]).all().all():
        raise ValueError("Incomplete Wessels primary program measurements.")
    prior = pd.read_csv(root / "results/shared_programs/wessels-marker-shifts.csv.gz", index_col="target")
    prior_symbols = markers[["stable_gene_id", "wessels_symbol"]].drop_duplicates().set_index("stable_gene_id")
    shifts = np.log2(archive["single_cpm"] + .05) - np.log2(archive["single_ref_cpm"] + .05)
    recorded = pd.DataFrame(shifts, index=archive["single_conditions"],
                            columns=prior_symbols.loc[archive["stable_gene_ids"], "wessels_symbol"])
    common = recorded.columns.intersection(prior.columns)
    if len(common) < 700:
        raise ValueError("Unexpectedly few shared markers for the previous single-condition RNA check.")
    np.testing.assert_allclose(recorded[common], prior.loc[recorded.index, common], atol=2e-12, rtol=0)
    halves, orders, receipts = knockdown_partitions(cells, counts, genes, markers, endpoints, pairs, scales,
                                                   order_counts, keys + values)
    native = ["observed_log", "observed_cpm", "log_null_log", "linear_null_log", "log_null_cpm", "linear_null_cpm",
              "log_scale", "cpm_scale", "negative_log_markers", "negative_linear_markers"]
    directory.mkdir(parents=True, exist_ok=True)
    tables = {"full-residuals.csv.gz": full[keys + values + native], "half-residuals.csv.gz": halves,
              "guide-order-residuals.csv.gz": orders,
              "pair-support.csv": pairs.merge(order_counts, left_on="pair_id", right_index=True, validate="one_to_one")}
    with TemporaryDirectory(dir=directory) as tmp:
        stage = Path(tmp)
        for name, table in tables.items():
            compression = {"method": "gzip", "mtime": 0, "compresslevel": 6} if name.endswith(".gz") else None
            table.to_csv(stage / name, index=False, float_format="%.17g", compression=compression)
        receipt = {"protocol_commit": "173f5ff5c72077d68a0d0719edf6e504d6d66055", "input_sha256": inputs,
                   "programs": len(endpoints), "unique_markers": len(genes), "eligible_pairs": len(pairs),
                   "pairs_with_two_orders": orders.pair_id.nunique(), "endogenous_library_features": 20631,
                   "cells_by_role": cells.condition_role.value_counts().to_dict(), "single_targets": len(recorded),
                   "single_shift_genes_verified": len(common), "seeds": list(range(4500, 4510)),
                   "normalization": "Full Wessels single RMS for each readout with log RMS floor 0.05.",
                   "order_definition": "Lexical order of both full construct labels. A has the first in primary and second in swapped. Parent/control A and B stay fixed.",
                   "half_assignment": "Barcode sorted; condition role, condition, construct and lane strata; S for singles and D for doubles.",
                   "partitions": receipts,
                   "output_sha256": {name: sha256((stage / name).read_bytes()).hexdigest() for name in tables}}
        (stage / "measurement-manifest.json").write_text(json.dumps(receipt, indent=2) + "\n")
        for name in [*tables, "measurement-manifest.json"]:
            (stage / name).replace(directory / name)
    print(f"Measured {len(endpoints)} Wessels programs and {len(pairs)} pairs.")


if __name__ == "__main__":
    main()
