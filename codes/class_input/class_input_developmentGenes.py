"""Measure raw gene shifts using whitelisted Norman or Wessels development and reference cells."""

import argparse
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

from .condition_shifts import condition_shifts
from .control_genes import FILES, GEO
from .selected_gene_matrix import selected_gene_matrix
from ..knockdown_replication.knockdown_cells import knockdown_cells
from ..program_ablation.allowed_cells import allowed_cells
from ..response_half_mask import response_half_mask
from ..shared_programs.screen_sources import screen_sources


def development_genes(root, screen, archive, output):
    """Score the 21 registered parent views and a pooled double view on each qualified stable gene ID."""
    qc = pd.read_csv(root / "results/family_inputs/control-genes.csv")
    genes = qc.loc[qc.eligible, "stable_gene_id"].to_numpy(dtype=str)
    with h5py.File(root / "data/h5ad" / FILES[screen], "r", rdcc_nbytes=67108864) as h5:
        cells, axis, _ = screen_sources(root, screen, h5, archive)
        singles, counts = selected_gene_matrix(h5["X"], cells, axis, genes)
        blocks = list(singles.groupby(["condition_role", "condition", "gemgroup"], sort=True).indices.values())
        masks = [np.ones(len(singles), dtype=bool)]
        for seed in range(4500, 4510):
            mask = response_half_mask(len(singles), blocks, seed)
            masks.extend([mask, ~mask])
        values = []
        for mask in masks:
            targets, each = condition_shifts(singles, counts, mask, "single", "S_control")
            values.append(each)
        del counts
        if screen == "norman":
            selected, pairs = allowed_cells(root)
            selected = selected.loc[selected.condition_role.isin(["D_control", "development"])].copy()
            barcodes = pd.Index(np.char.decode(h5["obs"].fields("index")[:].astype("S"), "utf-8"))
            positions = barcodes.get_indexer(selected.barcode)
            if (positions < 0).any():
                raise ValueError("A released Norman double barcode was missing.")
            selected.index = positions
            test = pd.read_csv(root / "results/pair_split/pairs.csv").query("split == 'test'")
        else:
            pairs = pd.read_csv(root / "results/wessels_freeze/pairs.csv")
            pairs["pair_id"] = pairs.target_a + "+" + pairs.target_b
            assignment = pd.read_csv(root / "results/wessels_singles/control-roles.csv")
            all_cells, _, _ = knockdown_cells(h5, pairs, assignment)
            selected = all_cells.loc[all_cells.condition_role.isin(["D_control", "development"])]
            test = pairs.iloc[:0]
        selected, double_counts = selected_gene_matrix(h5["X"], selected.sort_index(), axis, genes)
    ids, observed = condition_shifts(selected, double_counts, np.ones(len(selected), dtype=bool), "development", "D_control")
    pairs = pairs.set_index("pair_id").loc[ids]
    case_sizes = selected.loc[selected.condition_role.eq("development")].groupby("condition").size()
    if not np.array_equal(pairs.n_cells, case_sizes.reindex(ids)) or set(pairs.development_fold) != set(range(1,6)):
        raise ValueError("Development condition counts or fold identities disagree.")
    arrays = {"single": np.stack(values), "double": observed, "genes": genes, "targets": targets.to_numpy(dtype=str),
              "target_a": pairs.target_a.to_numpy(dtype=str), "target_b": pairs.target_b.to_numpy(dtype=str),
              "folds": pairs.development_fold.to_numpy(dtype=int), "test_target_a": test.target_a.to_numpy(dtype=str),
              "test_target_b": test.target_b.to_numpy(dtype=str)}
    np.savez(output, **arrays)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--archive", type=Path, default=GEO)
    parser.add_argument("--screen", choices=FILES, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    development_genes(args.root, args.screen, args.archive, args.output)
