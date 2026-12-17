"""Reduce the compressed count matrix to per-cell libraries and candidate marker counts."""

from collections.abc import Iterable
import gzip
from pathlib import Path

import numpy as np
import pandas as pd


def summarize_norman_counts(
    matrix_path: Path,
    features: pd.DataFrame,
    cells: pd.DataFrame,
    marker_symbols: Iterable[str],
    chunk_size: int = 1_000_000,
) -> tuple[np.ndarray, pd.DataFrame, dict[str, int]]:
    """Stream coordinate chunks into full-library totals and uniquely matched marker counts."""
    if chunk_size < 1:
        raise ValueError("The chunk size must be positive.")
    features_by_symbol = features["symbol"].value_counts()
    markers = [
        symbol for symbol in dict.fromkeys(marker_symbols)
        if features_by_symbol.get(symbol, 0) == 1
    ]
    marker_positions = {symbol: i for i, symbol in enumerate(markers)}
    # Index 0 is unused because Matrix Market coordinates start at 1.
    lookup = np.full(len(features) + 1, -1, dtype=np.int32)
    lookup[1:] = features["symbol"].map(marker_positions).fillna(-1).to_numpy(dtype=np.int32)
    libraries = np.zeros(len(cells), dtype=np.int64)
    counts = np.zeros((len(cells), len(markers)), dtype=np.int64)
    entries_read = 0
    total_umis = 0
    with gzip.open(matrix_path, "rb") as stream:
        if stream.readline().strip() != b"%%MatrixMarket matrix coordinate integer general":
            raise ValueError("Expected a Matrix Market integer coordinate matrix.")
        dimensions = stream.readline()
        while dimensions.startswith(b"%"):
            dimensions = stream.readline()
        n_features, n_barcodes, n_entries = map(int, dimensions.split())
        if (n_features, n_barcodes) != (len(features), len(cells)):
            raise ValueError("Matrix dimensions disagree with the supplied feature and barcode axes.")

        chunks = pd.read_csv(
            stream, sep=r"\s+", engine="c", header=None, names=["gene", "barcode", "umi"],
            dtype=np.int64, chunksize=chunk_size,
        )
        for chunk in chunks:
            gene = chunk["gene"].to_numpy()
            barcode = chunk["barcode"].to_numpy() - 1
            umi = chunk["umi"].to_numpy()
            if gene.min() < 1 or gene.max() > n_features:
                raise ValueError("A matrix row index is outside the feature axis.")
            if barcode.min() < 0 or barcode.max() >= n_barcodes:
                raise ValueError("A matrix column index is outside the barcode axis.")
            if umi.min() < 0:
                raise ValueError("Encountered a negative UMI count.")
            np.add.at(libraries, barcode, umi)
            marker = lookup[gene]
            selected = marker >= 0
            np.add.at(counts, (barcode[selected], marker[selected]), umi[selected])
            total_umis += int(umi.sum())
            entries_read += len(chunk)

    if entries_read != n_entries or int(libraries.sum()) != total_umis:
        raise ValueError("Count reduction failed the entry-count or total-UMI check.")
    matrix_stats = {
        "n_features": n_features, "n_barcodes": n_barcodes,
        "n_entries": entries_read, "total_umis": total_umis,
    }
    marker_counts = pd.DataFrame(counts, index=cells.index, columns=markers)
    return libraries, marker_counts, matrix_stats
