"""Archive sufficient integer counts for the registered single and control cell views."""

import argparse
import hashlib
import json
from pathlib import Path

import h5py
import numpy as np

from ..family_inputs.control_genes import FILES, GEO
from ..family_inputs.selected_gene_matrix import selected_gene_matrix
from ..response_half_mask import response_half_mask
from ..shared_programs.screen_sources import screen_sources
from .eligible_genes import eligible_genes
from .single_totals import single_totals


def measure_parent_pool(root, screen, archive, output):
    """Store full and ten A-half counts so the B-half counts can be reconstructed by subtraction."""
    genes = eligible_genes(root, screen).index.to_numpy(dtype=str)
    with h5py.File(root / "data/h5ad" / FILES[screen], "r", rdcc_nbytes=67108864) as handle:
        cells, axis, _ = screen_sources(root, screen, handle, archive)
        selected, counts = selected_gene_matrix(handle["X"], cells, axis, genes)
    blocks = list(selected.groupby(["condition_role", "condition", "gemgroup"], sort=True).indices.values())
    full = np.ones(len(selected), dtype=bool)
    targets, lanes, base = single_totals(selected, counts, full)
    pooled = {name: [value] for name, value in base.items()}
    for seed in range(4500, 4510):
        mask = response_half_mask(len(selected), blocks, seed)
        half_targets, half_lanes, half = single_totals(selected, counts, mask)
        if not np.array_equal(half_targets, targets) or not np.array_equal(half_lanes, lanes):
            raise ValueError("A registered half is missing a target or lane.")
        for name, value in half.items():
            if (value > base[name]).any():
                raise ValueError("A half total exceeds its parent total.")
            pooled[name].append(value)
    output.mkdir(parents=True, exist_ok=True)
    path = output / f"{screen}.npz"
    np.savez_compressed(path, targets=targets, genes=genes, lanes=lanes,
                        **{name: np.stack(values) for name, values in pooled.items()})
    frozen = root / "results/family_inputs"
    record = {"source_adata": FILES[screen], "half_seeds": list(range(4500, 4510)),
              "cells": {key: int(n) for key, n in selected.condition_role.value_counts().items()},
              "unique_genes": len(genes), "targets": len(targets), "control_lanes": lanes.tolist(),
              "sha256": {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in
                         [path, frozen / f"{screen}-memberships.csv", frozen / "control-genes.csv"]}}
    (output / f"{screen}-source.json").write_text(json.dumps(record, indent=2) + "\n")
    print(screen, path.stat().st_size, "bytes")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--screen", choices=FILES, required=True)
    parser.add_argument("--archive", type=Path, default=GEO)
    parser.add_argument("--output-dir", type=Path)
    args = parser.parse_args()
    measure_parent_pool(args.root, args.screen, args.archive, args.output_dir or args.root / "results/random_family_inputs")
