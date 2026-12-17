"""Independently check the first frozen Wessels pair against native raw-count measurements."""

import argparse
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

from ..cohort_audit_column import cohort_audit_column


def verify_pooled_pair(root, results):
    """Reconstruct one double, both parents and both reference pools directly from raw counts."""
    pairs = pd.read_csv(root / "results/wessels_freeze/pairs.csv").sort_values(["target_a", "target_b"])
    first = pairs.iloc[0]
    pair = first.target_a + "+" + first.target_b
    controls = pd.read_csv(root / "results/wessels_singles/control-roles.csv")
    pooled = pd.read_csv(results / "full-residuals.csv.gz").query("pair_id == @pair").set_index("program_id")
    markers = pd.read_csv(root / "results/shared_panel_freeze/markers.csv").query("program_id in @pooled.index")
    genes = markers[["stable_gene_id", "wessels_symbol"]].drop_duplicates().set_index("stable_gene_id").sort_index()
    weights = markers.pivot(index="stable_gene_id", columns="program_id", values="weight").fillna(0)
    weights = weights.loc[genes.index, pooled.index]
    if len(pooled) != 32 or len(genes) != 749:
        raise ValueError("The raw count audit requires the 32 shared primary programs and 749 markers.")
    with h5py.File(root / "data/h5ad/WesselsSatija2023.h5ad", "r") as raw:
        symbols = pd.Index(cohort_audit_column(raw, "var/gene_symbol"))
        gene_columns = symbols.get_indexer(genes.wessels_symbol)
        if not np.all((gene_columns >= 0) & (gene_columns < 20631)) or symbols[20631] != "eGFP":
            raise ValueError("Unexpected endogenous feature axis.")
        columns = np.full(len(symbols), -1, dtype=int)
        columns[gene_columns] = np.arange(len(genes))
        role = cohort_audit_column(raw, "obs/Guide.Class")
        target = cohort_audit_column(raw, "obs/perturbation")
        lane = cohort_audit_column(raw, "obs/10X_lane")
        groups = np.full(len(target), "", dtype=object)
        for parent in (first.target_a, first.target_b):
            groups[(role == "Single") & (target == parent)] = parent
        groups[(role == "Dual") & (target == pair.replace("+", "_"))] = pair
        for reference in ("S", "D"):
            groups[controls.loc[controls.pool.eq(reference), "source_row"]] = reference
        matrix = raw["X"]
        ptr = matrix["indptr"][:]
        counts, libraries = {}, {}
        for row in np.flatnonzero(groups != ""):
            key = (groups[row], lane[row])
            if key not in counts:
                counts[key] = np.zeros(len(genes))
                libraries[key] = 0
            positions = slice(ptr[row], ptr[row + 1])
            indices, values = matrix["indices"][positions], matrix["data"][positions]
            libraries[key] += values[indices < 20631].sum(dtype=np.float64)
            mapped = columns[indices]
            np.add.at(counts[key], mapped[mapped >= 0], values[mapped >= 0])
    shifts, linear, reference_levels = {}, {}, {}
    for condition, reference in ((first.target_a, "S"), (first.target_b, "S"), (pair, "D")):
        lanes = [l for c, l in counts if c == condition]
        library = sum(libraries[condition, l] for l in lanes)
        actual = 1e6 * sum(counts[condition, l] for l in lanes) / library
        expected = sum(libraries[condition, l] * (1e6 * counts[reference, l] / libraries[reference, l])
                       for l in lanes) / library
        shifts[condition] = np.log2((actual + .05) / (expected + .05))
        linear[condition] = actual - expected
        reference_levels[condition] = expected
    expected = reference_levels[pair]
    predicted_log_level = np.maximum(0, (expected + .05) * np.exp2(shifts[first.target_a] + shifts[first.target_b]) - .05)
    predicted_linear_level = np.maximum(0, expected + linear[first.target_a] + linear[first.target_b])
    readouts = {"observed_log": shifts[pair], "observed_cpm": linear[pair],
                "log_null_log": np.log2((predicted_log_level + .05) / (expected + .05)),
                "linear_null_log": np.log2((predicted_linear_level + .05) / (expected + .05)),
                "log_null_cpm": predicted_log_level - expected, "linear_null_cpm": predicted_linear_level - expected}
    for name, marker_values in readouts.items():
        np.testing.assert_allclose(marker_values @ weights, pooled[name], atol=1e-9, rtol=1e-11,
                                   err_msg=f"{pair}, {name} differs from the native raw-count reconstruction.")
    return pair


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--results-dir", type=Path)
    args = parser.parse_args()
    checked = verify_pooled_pair(args.root, args.results_dir or args.root / "results/knockdown_replication")
    print(f"{checked}: verified all 192 pooled native measurements and additive expectations.")
