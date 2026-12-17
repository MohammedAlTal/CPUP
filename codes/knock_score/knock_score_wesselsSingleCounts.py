import h5py
import numpy as np
import pandas as pd
from scipy import sparse

from .cohort_audit_column import cohort_audit_column


def wessels_single_counts(
    handle: h5py.File, cells: pd.DataFrame, targets: pd.Index, candidates: set[str],
) -> tuple[pd.DataFrame, sparse.csr_matrix, pd.DataFrame]:
    """Read only selected CSR rows, recompute endogenous RNA totals and screen markers using S controls."""
    symbols = pd.Index(cohort_audit_column(handle, "var/gene_symbol"))
    boundary = symbols.get_loc("eGFP")
    expected = ["eGFP", "Blast", "Cas9", "Puro", "Cas13d", "AsCas12a", "MeCP2", "KRAB"]
    matrix = handle["X"]
    if boundary != 20631 or symbols[boundary:boundary + len(expected)].tolist() != expected:
        raise ValueError("Unrecognized Wessels RNA feature boundary.")
    if matrix.attrs["encoding-type"] != "csr_matrix" or matrix.attrs["shape"][1] != len(symbols):
        raise ValueError("Expected the Wessels cell-by-feature CSR matrix.")
    rows = cells.index.to_numpy()
    if not cells.index.is_monotonic_increasing or not cells.index.is_unique:
        raise ValueError("Selected cells must follow the source row order without duplicates.")
    offsets = matrix["indptr"][:]
    runs = np.split(rows, np.flatnonzero(np.diff(rows) > 1) + 1)
    sections = [slice(offsets[run[0]], offsets[run[-1] + 1]) for run in runs]
    data, indices = matrix["data"], matrix["indices"]
    values = np.concatenate([data[section] for section in sections])
    columns = np.concatenate([indices[section] for section in sections])
    if not np.issubdtype(values.dtype, np.integer) or np.any(values < 0):
        raise ValueError("The Wessels RNA layer must contain nonnegative integer counts.")
    pointers = np.r_[0, np.cumsum(offsets[rows + 1] - offsets[rows])]
    counts = sparse.csr_matrix((values, columns, pointers), shape=(len(rows), len(symbols)))[:, :boundary]
    counts.sum_duplicates()
    counts.eliminate_zeros()
    cells = cells.assign(library_umis=np.asarray(counts.sum(axis=1)).ravel(),
                         published_rna_umis=handle["obs/ncounts"][:][rows])
    if cells[["library_umis", "published_rna_umis"]].le(0).any().any():
        raise ValueError("A selected Wessels cell has an invalid RNA library size.")
    order = np.argsort(cells.barcode.to_numpy())
    cells = cells.iloc[order].reset_index(drop=True)
    symbols = symbols[:boundary]
    excluded = set(targets) | {"VPRBP", "DCAF1"}
    keep = symbols.isin(candidates - excluded) & ~symbols.duplicated(keep=False)
    selected = counts[:, keep][order]
    reference = cells.condition_role.eq("S_control").to_numpy()
    control_counts = selected[reference]
    coverage = pd.DataFrame({
        "detection_percent": 100 * control_counts.getnnz(axis=0) / reference.sum(),
        "cpm": 1e6 * np.asarray(control_counts.sum(axis=0)).ravel() / cells.loc[reference, "library_umis"].sum(),
    }, index=symbols[keep])
    eligible = coverage.detection_percent.ge(5) & coverage.cpm.ge(1)
    return cells, selected[:, eligible.to_numpy()], coverage.loc[eligible]
