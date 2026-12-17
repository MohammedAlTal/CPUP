import h5py
import numpy as np
import pandas as pd

from ..family_inputs.control_genes import FILES
from ..family_inputs.selected_gene_matrix import selected_gene_matrix
from ..knockdown_replication.knockdown_cells import knockdown_cells
from ..program_ablation.allowed_cells import allowed_cells
from ..shared_programs.screen_sources import screen_sources


def selected_cells(root, dataset, archive, genes):
    """Read only the registered training double, control and single-cell rows for the two screens."""
    with h5py.File(root / "data/h5ad" / FILES[dataset], "r", rdcc_nbytes=67108864) as h5:
        single, axis, _ = screen_sources(root, dataset, h5, archive)
        if dataset == "norman":
            meta, pairs = allowed_cells(root)
            barcodes = pd.Index(np.char.decode(h5["obs"].fields("index")[:].astype("S"), "utf-8"))
            source = barcodes.get_indexer(meta.barcode)
            if (source < 0).any():
                raise ValueError("Missing whitelisted Norman cell.")
            meta.index = source
        else:
            pairs = pd.read_csv(root / "results/wessels_freeze/pairs.csv")
            pairs["pair_id"] = pairs.target_a + "+" + pairs.target_b
            control = pd.read_csv(root / "results/wessels_singles/control-roles.csv")
            meta, _, _ = knockdown_cells(h5, pairs, control)
        if set(meta.condition_role) != {"single", "S_control", "development", "D_control"} or meta.barcode.duplicated().any():
            raise ValueError("Expected distinct single, development double and S/D control cells.")
        meta["single_condition"] = single.condition
        cells, counts = selected_gene_matrix(h5["X"], meta.sort_index(), axis, genes)
    return cells, counts, pairs.set_index("pair_id", drop=False, verify_integrity=True)
