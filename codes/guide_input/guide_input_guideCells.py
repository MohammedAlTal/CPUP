import h5py
import numpy as np
import pandas as pd

from ..cross_panel_inputs.audit_pair_views import audit_pair_views
from ..family_inputs.control_genes import FILES
from ..family_inputs.selected_gene_matrix import selected_gene_matrix
from ..knockdown_replication.knockdown_cells import knockdown_cells
from ..response_half_mask import response_half_mask
from ..shared_programs.wessels_feature_axis import wessels_feature_axis


def guide_cells(root, pair_ids, genes, archive):
    """Reconstruct the archived barcode split before reading RNA only from 86 pairs and their D controls."""
    results = root / "results"
    pairs = pd.read_csv(results / "wessels_freeze/pairs.csv")
    pairs["pair_id"] = pairs.target_a + "+" + pairs.target_b
    controls = pd.read_csv(results / "wessels_singles/control-roles.csv")
    old = pd.read_csv(results / "cross_panel_inputs/wessels-partitions.csv")
    with h5py.File(root / "data/h5ad" / FILES["wessels"], "r", rdcc_nbytes=67108864) as h5:
        cells, _, support = knockdown_cells(h5, pairs, controls)
        eligible = support.min(axis=1).ge(30)
        if len(pair_ids) != 86 or set(pair_ids) != set(support.index[eligible]):
            raise ValueError("The reciprocal guide-order cohort changed.")
        cells = cells.sort_values("barcode")
        strata = ["condition_role", "condition", "construct", "gemgroup"]
        blocks = list(cells.groupby(strata, sort=True).indices.values())
        split = response_half_mask(len(cells), blocks, 4500)
        cells["half_a"] = split
        stamps = pd.DataFrame(audit_pair_views(cells, split, ~split, "wessels", "half", 4500))
        archived = old.loc[old.view.eq("half") & old.seed.eq(4500)]
        pd.testing.assert_frame_equal(stamps, archived.reset_index(drop=True))
        keep = (cells.condition_role.eq("development") & cells.condition.isin(pair_ids)) | cells.condition_role.eq("D_control")
        selected = cells.loc[keep].sort_index()
        if set(selected.condition_role) != {"development", "D_control"} or selected.condition_role.eq("D_control").sum() != 141:
            raise ValueError("Unexpected guide-panel RNA input rows.")
        axis = wessels_feature_axis(h5, archive)
        selected, counts = selected_gene_matrix(h5["X"], selected, axis, genes)
    return selected, counts, support.loc[pair_ids]
