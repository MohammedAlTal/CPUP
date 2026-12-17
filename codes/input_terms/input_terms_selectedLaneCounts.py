import numpy as np
import pandas as pd
from scipy import sparse


def selected_lane_counts(handle, cells, markers, *, partition_column=None):
    """Pool full libraries and frozen marker counts by condition and lane using only whitelisted CSR row spans."""
    roles = {"single", "S_control", "development", "D_control"}
    if set(cells.condition_role) != roles or cells.barcode.duplicated().any():
        raise ValueError("Only the four distinct, prespecified cell pools may enter the extraction.")
    matrix = handle["X"]
    encoding = matrix.attrs.get("encoding-type", matrix.attrs.get("h5sparse_format"))
    if encoding not in {"csr", "csr_matrix"}:
        raise ValueError("Expected row-addressable CSR integer counts.")
    axis = pd.Index(np.char.decode(handle["obs"].fields("index")[:].astype("S"), "utf-8"))
    genes = pd.Index(np.char.decode(handle["var"]["index"].astype("S"), "utf-8"))
    symbols = handle["uns/gene_symbols_categories"].asstr()[:][handle["var"]["gene_symbols"]]
    frozen = markers[["stable_gene_id", "norman_symbol"]].drop_duplicates().sort_values("stable_gene_id")
    if not genes.is_unique or not axis.is_unique or frozen.stable_gene_id.duplicated().any():
        raise ValueError("Ambiguous feature or barcode identities.")
    col = genes.get_indexer(frozen.stable_gene_id)
    if min(col) < 0 or not np.array_equal(symbols[col], frozen.norman_symbol):
        raise ValueError("A frozen stable gene identity disagrees with the Norman axis.")
    cells = cells.assign(source_row=axis.get_indexer(cells.barcode)).sort_values("source_row", ignore_index=True)
    if cells.source_row.min() < 0 or cells.source_row.duplicated().any():
        raise ValueError("Whitelisted barcodes must map to distinct raw rows.")
    keys = ["condition_role", "condition", "gemgroup"]
    if partition_column is not None:
        if partition_column in keys or cells[partition_column].isna().any():
            raise ValueError("Every selected cell requires a separate, nonmissing partition label.")
        keys.append(partition_column)
    groups = cells.groupby(keys, sort=True)
    pooled = groups.library_umis.sum().reset_index()
    group_ids = groups.ngroup().to_numpy()
    accumulator = np.zeros((len(pooled), len(col)), dtype=np.int64)
    pointers = matrix["indptr"][:]
    data, indices = matrix["data"], matrix["indices"]
    for start in range(0, len(cells), 500):
        batch = cells.iloc[start:start + 500]
        rows = batch.source_row.to_numpy()
        runs = np.split(rows, np.flatnonzero(np.diff(rows) != 1) + 1)
        spans = [slice(pointers[run[0]], pointers[run[-1]+1]) for run in runs]
        values = np.concatenate([data[span] for span in spans])
        columns = np.concatenate([indices[span] for span in spans])
        if not np.isfinite(values).all() or np.any(values < 0) or np.any(values != np.floor(values)):
            raise ValueError("Noninteger or negative raw RNA counts.")
        ptr = np.r_[0, np.cumsum(pointers[rows + 1] - pointers[rows], dtype=np.int64)]
        full = sparse.csr_matrix((values.astype(np.int32), columns, ptr), shape=(len(rows), len(genes)))
        if not np.array_equal(np.asarray(full.sum(axis=1)).ravel(), batch.library_umis):
            raise ValueError("Raw RNA library totals disagree with the frozen cell extract.")
        np.add.at(accumulator, group_ids[batch.index], full[:, col].toarray())
    return pd.concat([pooled, pd.DataFrame(accumulator, columns=frozen.stable_gene_id)], axis=1)
