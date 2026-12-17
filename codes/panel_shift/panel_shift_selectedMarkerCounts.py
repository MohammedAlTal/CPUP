import hashlib

import numpy as np
from scipy import sparse


def selected_marker_counts(matrix, cells, genes, candidates):
    """Read only selected CSR rows and retain candidate counts and each cell's full RNA denominator."""
    shape = matrix.attrs.get("shape", matrix.attrs.get("h5sparse_shape"))
    encoding = matrix.attrs.get("encoding-type", matrix.attrs.get("h5sparse_format"))
    if encoding not in {"csr_matrix", "csr"} or len(genes) > shape[1]:
        raise ValueError("Expected a cell-by-feature CSR counts matrix.")
    if not cells.condition_role.isin(["single", "S_control"]).all():
        raise ValueError("Expression rows must be frozen singles or S controls.")
    pointers = matrix["indptr"][:]
    data, indices = matrix["data"], matrix["indices"]
    rows = cells.index.to_numpy()
    if np.any(np.diff(rows) <= 0):
        raise ValueError("Selected source rows must be increasing and distinct.")
    unique = genes.loc[genes.gene.isin(candidates) & ~genes.gene.duplicated(keep=False)]
    columns = unique.index.to_numpy()
    chunks, totals = [], []
    for batch in np.array_split(rows, (len(rows) + 499) // 500):
        runs = np.split(batch, np.flatnonzero(np.diff(batch) != 1) + 1)
        spans = [slice(pointers[r[0]], pointers[r[-1] + 1]) for r in runs]
        values = np.concatenate([data[s] for s in spans])
        if not np.isfinite(values).all() or np.any(values < 0) or np.any(values != np.floor(values)):
            raise ValueError("The matrix must contain nonnegative integer RNA counts.")
        cols = np.concatenate([indices[s] for s in spans])
        ptr = np.r_[0, np.cumsum(pointers[batch + 1] - pointers[batch], dtype=np.int64)]
        block = sparse.csr_matrix((values.astype(np.int32), cols, ptr), shape=(len(batch), shape[1]))[:, :len(genes)]
        totals.append(np.asarray(block.sum(axis=1)).ravel())
        chunks.append(block[:, columns])
    libraries = np.concatenate(totals)
    if np.any(libraries <= 0) or ("library_umis" in cells and not np.array_equal(libraries, cells.library_umis)):
        raise ValueError("Selected endogenous RNA totals failed verification.")
    counts = sparse.vstack(chunks, format="csr")
    counts.sum_duplicates()
    counts.eliminate_zeros()
    order = np.argsort(cells.barcode.to_numpy())
    sorted_cells = cells.assign(library_umis=libraries).iloc[order].reset_index(drop=True)
    counts = counts[order]
    counts.sort_indices()
    digest = hashlib.sha256(sorted_cells[["barcode", "condition_role", "condition", "gemgroup", "library_umis"]]
                            .to_csv(index=False).encode("utf-8"))
    digest.update(unique.to_csv(index=False).encode("utf-8"))
    for a in (counts.indptr, counts.indices, counts.data):
        digest.update(a.astype("<i8", copy=False).tobytes())
    return sorted_cells, counts, unique, digest.hexdigest()
