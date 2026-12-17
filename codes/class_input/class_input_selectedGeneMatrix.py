import numpy as np
from scipy import sparse


def selected_gene_matrix(matrix, cells, axis, genes):
    """Read whitelisted cell rows, retain eligible genes, and count endogenous libraries before filtering."""
    rows = cells.index.to_numpy(dtype=int)
    columns = axis.set_index("feature_id").reindex(genes)
    if columns.gene.isna().any() or not cells.index.is_unique or np.any(np.diff(rows) <= 0):
        raise ValueError("Missing or duplicated cell or gene axis.")
    cols = axis.feature_id.reset_index(drop=True)
    column_indices = cols.to_frame().set_index("feature_id").index.get_indexer(genes)
    pointers = matrix["indptr"][:]
    values, indices = matrix["data"], matrix["indices"]
    shape = matrix.attrs.get("shape", matrix.attrs.get("h5sparse_shape"))
    chunks, libraries = [], []
    for batch in np.array_split(rows, max(1, (len(rows) + 749) // 750)):
        spans = np.split(batch, np.flatnonzero(np.diff(batch) > 1) + 1)
        segments = [slice(pointers[b[0]], pointers[b[-1] + 1]) for b in spans]
        data = np.concatenate([values[segment] for segment in segments])
        pos = np.concatenate([indices[segment] for segment in segments])
        if (data < 0).any() or not np.all(data.astype(np.int32) == data):
            raise ValueError("Expected untransformed nonnegative integer RNA counts.")
        ptr = np.r_[0, np.cumsum(pointers[batch + 1] - pointers[batch], dtype=np.int64)]
        block = sparse.csr_matrix((data.astype(np.int32), pos, ptr), shape=(len(batch), shape[1]))[:, :len(axis)]
        libraries.append(np.asarray(block.sum(axis=1)).ravel())
        chunks.append(block[:, column_indices])
    sizes = np.concatenate(libraries)
    if np.any(sizes <= 0) or ("library_umis" in cells and not np.array_equal(cells.library_umis, sizes)):
        raise ValueError("Endogenous library totals disagree with prior measurements.")
    cells = cells.assign(library_umis=sizes)
    order = np.argsort(cells.barcode.to_numpy())
    return cells.iloc[order].reset_index(drop=True), sparse.vstack(chunks, format="csr")[order]
