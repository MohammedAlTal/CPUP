import h5py
import numpy as np
import pandas as pd

from .cohort_audit_column import cohort_audit_column


def wessels_single_cells(handle: h5py.File, seed: int) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Verify the single and negative labels, then balance control roles within lanes and constructs."""
    cells = pd.DataFrame({
        "barcode": cohort_audit_column(handle, "obs/cell_barcode"),
        "gemgroup": cohort_audit_column(handle, "obs/10X_lane"),
        "construct": cohort_audit_column(handle, "obs/CRISPRcas13_Array"),
        "target": cohort_audit_column(handle, "obs/perturbation"),
        "role": cohort_audit_column(handle, "obs/Guide.Class"),
    })
    cells.index.name = "source_row"
    classes = cells.role.map({"NT": 0, "Single": 1, "Dual": 2})
    if not np.array_equal(classes, handle["obs/nperts"][:]) or cells.barcode.duplicated().any():
        raise ValueError("Inconsistent Wessels assignment counts or cell identifiers.")
    controls = cells.loc[cells.role.eq("NT")].copy()
    singles = cells.loc[cells.role.eq("Single")].copy()
    if not controls.target.eq("control").all() or not controls.construct.str.fullmatch(
        r"NT[234]?_g1:NT[234]?_g2"
    ).all():
        raise ValueError("The Wessels reference must contain only non-targeting controls.")
    expected = (singles.construct.eq(singles.target + "_g1:NT_g2")
                | singles.construct.eq("NT_g1:" + singles.target + "_g2"))
    if not expected.all() or singles.target.eq("control").any():
        raise ValueError("Wessels single-gene labels disagree with their array assignments.")

    random = np.random.default_rng(seed)
    offset = 0
    roles = np.array(["S", "D", "T"])
    for _, block in controls.groupby(["gemgroup", "construct"], sort=True):
        shuffled = random.permutation(block.sort_values("barcode").index.to_numpy())
        controls.loc[shuffled, "pool"] = roles[(np.arange(len(block)) + offset) % 3]
        offset = (offset + len(block)) % 3
    assignment = controls[["gemgroup", "pool"]].reset_index()
    paired = set(cells.loc[cells.role.eq("Dual"), "target"].str.split("_").explode())
    support = singles.groupby("target").agg(n_cells=("barcode", "size"), n_lanes=("gemgroup", "nunique"))
    support["used"] = support.n_cells.ge(30)
    support["occurs_in_pair"] = support.index.isin(paired)
    if set(support.index) - paired != {"ATXN7L3", "CD14"} or len(support) != 28:
        raise ValueError("Wessels single and paired target labels have changed.")
    selected = singles[singles.target.isin(support.index[support.used])]
    reference = controls[controls.pool.eq("S")]
    selected = selected.assign(condition_role="single", condition=selected.target)
    reference = reference.assign(condition_role="S_control", condition=reference.construct)
    return pd.concat([selected, reference]).sort_index(), assignment, support
