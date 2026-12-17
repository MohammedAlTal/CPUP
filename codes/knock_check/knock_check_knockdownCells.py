import numpy as np
import pandas as pd

from ..cohort_audit_column import cohort_audit_column
from ..wessels_single_cells import wessels_single_cells


def knockdown_cells(handle, pairs, control_assignment):
    """Verify parent, pair and control identities and label the two ordered guides within each pair."""
    single_cells, assignments, support = wessels_single_cells(handle, 4480)
    pd.testing.assert_frame_equal(assignments, control_assignment, check_dtype=False)
    fields = {"barcode": "cell_barcode", "gemgroup": "10X_lane", "construct": "CRISPRcas13_Array",
              "target": "perturbation", "role": "Guide.Class"}
    meta = pd.DataFrame({key: cohort_audit_column(handle, "obs/" + field) for key, field in fields.items()})
    permitted = assignments.query("pool == 'D'").source_row
    meta.loc[permitted, "condition_role"] = "D_control"
    meta.loc[permitted, "condition"] = meta.loc[permitted, "construct"]
    meta.loc[single_cells.index, ["condition_role", "condition"]] = single_cells[["condition_role", "condition"]]
    pairs_by_label = pairs.set_index(pairs.target_a + "_" + pairs.target_b)
    dual = meta.role.eq("Dual") & meta.target.isin(pairs_by_label.index)
    parents = pairs_by_label.loc[meta.loc[dual, "target"]]
    first = (parents.target_a + "_g1:" + parents.target_b + "_g2").to_numpy()
    second = (parents.target_b + "_g1:" + parents.target_a + "_g2").to_numpy()
    arrays = meta.loc[dual, "construct"].to_numpy()
    if not np.all((arrays == first) | (arrays == second)):
        raise ValueError("A Wessels double array differs from its frozen source-target pair.")
    meta.loc[dual, "condition_role"] = "development"
    meta.loc[dual, "condition"] = parents.pair_id.to_numpy()
    meta["order"] = 0
    earlier = np.where(first < second, first, second)
    meta.loc[dual, "order"] = np.where(arrays == earlier, 1, 2)
    cells = meta.loc[meta.condition_role.notna()].copy()
    counts = pd.crosstab(meta.loc[dual, "condition"], meta.loc[dual, "order"]).reindex(
        index=pairs.pair_id, columns=[1, 2], fill_value=0)
    parents_support = support.query("used")
    if (len(counts) != 136 or len(parents_support) != 26 or cells.barcode.duplicated().any()
            or (counts.min(axis=1) >= 30).sum() != 86
            or not np.array_equal(counts.sum(axis=1), pairs.n_cells)
            or not np.array_equal(parents_support.loc[pairs.target_a, "n_cells"], pairs.single_a_cells)
            or not np.array_equal(parents_support.loc[pairs.target_b, "n_cells"], pairs.single_b_cells)
            or cells.condition_role.value_counts().reindex(["single", "S_control", "D_control"]).tolist()
            != [2146, 142, 141]):
        raise ValueError("Unexpected Wessels pair, parent or reference support.")
    return cells, support, counts.rename(columns={1: "order_1_cells", 2: "order_2_cells"})
