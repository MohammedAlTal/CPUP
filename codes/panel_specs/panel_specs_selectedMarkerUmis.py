import gzip
from pathlib import Path

import numpy as np
import pandas as pd


def selected_marker_umis(
    matrix_path: Path, features: pd.DataFrame, barcode_groups: np.ndarray, markers: list[str],
    n_groups: int, chunk_size: int,
) -> np.ndarray:
    """Filter matrix entries by allowed barcode before summing requested markers into condition-lane groups."""
    if chunk_size < 1 or n_groups < 1 or len(markers) != len(set(markers)):
        raise ValueError("Expected positive group and chunk sizes and unique markers.")
    if barcode_groups.min() < -1 or barcode_groups.max() >= n_groups:
        raise ValueError("Barcode groups must be -1 for excluded cells or a valid group number.")
    symbols = features["symbol"]
    if not symbols.value_counts().reindex(markers, fill_value=0).eq(1).all():
        raise ValueError("Each measured marker must have exactly one feature row.")
    marker_index = np.full(len(features) + 1, -1, dtype=np.int32)
    positions = {marker: index for index, marker in enumerate(markers)}
    marker_index[1:] = symbols.map(positions).fillna(-1).to_numpy(dtype=np.int32)
    sums = np.zeros((n_groups, len(markers)), dtype=np.int64)
    with gzip.open(matrix_path, "rb") as stream:
        if stream.readline().strip() != b"%%MatrixMarket matrix coordinate integer general":
            raise ValueError("Expected a Matrix Market integer coordinate matrix.")
        dimensions = stream.readline()
        while dimensions.startswith(b"%"):
            dimensions = stream.readline()
        n_features, n_barcodes, n_entries = map(int, dimensions.split())
        if (n_features, n_barcodes) != (len(features), len(barcode_groups)):
            raise ValueError("Count matrix dimensions and metadata axes disagree.")
        n_read = 0
        for block in pd.read_csv(stream, sep=r"\s+", engine="c", names=["gene", "barcode", "umi"],
                                 header=None, dtype=np.int64, chunksize=chunk_size):
            barcodes = block["barcode"].to_numpy()
            if barcodes.min() < 1 or barcodes.max() > n_barcodes:
                raise ValueError("A barcode position is outside the matrix axis.")
            groups = barcode_groups[barcodes - 1]
            keep_cell = groups >= 0
            genes = block["gene"].to_numpy()[keep_cell]
            if np.any(genes < 1) or np.any(genes > n_features):
                raise ValueError("A gene position is outside the matrix axis.")
            columns = marker_index[genes]
            keep_marker = columns >= 0
            counts = block["umi"].to_numpy()[keep_cell][keep_marker]
            if np.any(counts < 0):
                raise ValueError("A selected UMI count is negative.")
            np.add.at(sums, (groups[keep_cell][keep_marker], columns[keep_marker]), counts)
            n_read += len(block)
        if n_read != n_entries:
            raise ValueError("Sparse entry count differs from the matrix header.")
    return sums
