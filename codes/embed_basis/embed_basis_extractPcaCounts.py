import gzip
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse


def extract_pca_counts(matrix_path: Path, features: pd.DataFrame, barcodes: pd.Index,
                       genes: pd.DataFrame, cells: pd.DataFrame) -> sparse.csr_matrix:
    """Stream the raw matrix, retaining only the sampled barcodes and shared genes."""
    rows = np.full(len(barcodes), -1, dtype=np.int32)
    cell_positions = barcodes.get_indexer(cells.barcode)
    if np.any(cell_positions < 0):
        raise ValueError("A sampled barcode is absent from the GEO matrix.")
    rows[cell_positions] = np.arange(len(cells))
    cols = np.full(len(features), -1, dtype=np.int32)
    cols[genes.index] = np.arange(len(genes))
    row_parts, col_parts, count_parts = [], [], []
    libraries = np.zeros(len(cells), dtype=np.int64)
    with gzip.open(matrix_path, "rb") as stream:
        if stream.readline().strip() != b"%%MatrixMarket matrix coordinate integer general":
            raise ValueError("Expected an integer coordinate count matrix.")
        line = stream.readline()
        while line.startswith(b"%"):
            line = stream.readline()
        n_genes, n_cells, entries = map(int, line.split())
        if (n_genes, n_cells) != (len(features), len(barcodes)):
            raise ValueError("GEO axes disagree with the matrix dimensions.")
        n_read = 0
        for block in pd.read_csv(stream, sep=r"\s+", names=["gene", "cell", "count"],
                                 dtype=np.int32, chunksize=500_000):
            n_read += len(block)
            row = rows[block["cell"].to_numpy() - 1]
            selected = row >= 0
            row = row[selected]
            umi = block["count"].to_numpy()[selected]
            col = cols[block["gene"].to_numpy()[selected] - 1]
            np.add.at(libraries, row, umi)
            use = col >= 0
            row_parts.append(row[use])
            col_parts.append(col[use])
            count_parts.append(umi[use])
    if entries != n_read or not np.array_equal(libraries, cells.library_umis.to_numpy()):
        raise ValueError("The source matrix or sampled whole-library counts differ from the published release.")
    counts = sparse.csr_matrix((np.concatenate(count_parts), (np.concatenate(row_parts), np.concatenate(col_parts))),
                               shape=(len(cells), len(genes)), dtype=np.int32)
    if (np.any(counts.data < 0) or np.any(counts.getnnz(axis=1) == 0)):
        raise ValueError("Every cell must have a positive library on the common background.")
    return counts
