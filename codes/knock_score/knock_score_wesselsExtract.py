import h5py
import numpy as np
import pandas as pd

from .cohort_audit_column import cohort_audit_column
from .wessels_single_cells import wessels_single_cells
from .wessels_single_counts import wessels_single_counts


def wessels_extract(root, pairs, panels):
    """Verify source labels and extract only eligible RNA markers, library sizes and sampling strata."""
    pair_names = pd.Index(pairs.target_a + "_" + pairs.target_b)
    markers = sum(panels.values(), [])
    with h5py.File(root / "data/h5ad/WesselsSatija2023.h5ad", "r") as f:
        _, pools, support = wessels_single_cells(f, 4480)
        pd.testing.assert_frame_equal(pools, pd.read_csv(root / "results/wessels_singles/control-roles.csv"),
                                      check_dtype=False)
        raw = pd.DataFrame({key: cohort_audit_column(f, "obs/" + field) for key, field in
                            [("barcode", "cell_barcode"), ("gemgroup", "10X_lane"),
                             ("construct", "CRISPRcas13_Array"), ("target", "perturbation"),
                             ("role", "Guide.Class")]})
        singles = raw.role.eq("Single") & raw.target.isin(support.index[support.used])
        doubles = raw.role.eq("Dual") & raw.target.isin(pair_names)
        decoded = raw.loc[doubles, "construct"].str.replace("_g1:", ":", regex=False).str.removesuffix("_g2")
        if not decoded.str.split(":").map(lambda x: "_".join(sorted(x))).equals(raw.loc[doubles, "target"]):
            raise ValueError("An array disagrees with the canonical pair label.")
        raw.loc[pools.source_row, "pool"] = pools.pool.to_numpy()
        raw.loc[singles, "pool"] = "single"
        raw.loc[doubles, "pool"] = "double"
        raw = raw[raw.pool.notna()].copy()
        raw["condition_role"] = raw.pool.where(raw.role.ne("NT"), raw.pool + "_control")
        raw["condition"] = raw.target.where(raw.role.ne("NT"), raw.construct)
        cells, counts, coverage = wessels_single_counts(f, raw, support.index, set(markers))
    if set(coverage.index) != set(markers) or cells.barcode.duplicated().any():
        raise ValueError("Missing eligible markers or duplicated barcodes.")
    cells["guide_identity"] = cells.construct
    cells["condition_id"] = -1
    for label, names in [("single", support.index[support.used]), ("double", pair_names)]:
        mask = cells.pool.eq(label)
        cells.loc[mask, "condition_id"] = names.get_indexer(cells.loc[mask, "target"])
        expected = support.loc[names, "n_cells"] if label == "single" else pairs.n_cells
        if not np.array_equal(np.bincount(cells.loc[mask, "condition_id"]), expected):
            raise ValueError("Frozen cell support changed.")
    cols = ["barcode", "condition_id", "condition", "condition_role", "pool", "gemgroup",
            "guide_identity", "library_umis", "published_rna_umis"]
    return pd.concat([cells[cols], pd.DataFrame(counts.toarray(), columns=coverage.index)[markers]], axis=1)
