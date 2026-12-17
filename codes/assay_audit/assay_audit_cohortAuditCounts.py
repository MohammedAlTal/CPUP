import h5py
import numpy as np


def cohort_audit_counts(matrix: h5py.Group) -> tuple[np.ndarray, np.ndarray]:
    """Check sparse count values in blocks and return cell and feature totals."""
    layout = matrix.attrs.get("encoding-type", matrix.attrs.get("h5sparse_format"))
    shape = matrix.attrs.get("shape", matrix.attrs.get("h5sparse_shape"))
    if layout not in ("csr", "csr_matrix", "csc_matrix"):
        raise ValueError(f"Unexpected sparse layout in {matrix.name}")
    column_major = layout == "csc_matrix"
    major_size, minor_size = reversed(shape) if column_major else shape
    pointers = matrix["indptr"][:]
    if len(pointers) != major_size + 1 or pointers[0] != 0 or np.any(np.diff(pointers) < 0):
        raise ValueError(f"Malformed sparse boundaries in {matrix.name}")
    if pointers[-1] != len(matrix["data"]) or pointers[-1] != len(matrix["indices"]):
        raise ValueError(f"Inconsistent sparse array lengths in {matrix.name}")
    major = np.zeros(major_size, dtype=np.int64)
    minor = np.zeros(minor_size, dtype=np.int64)
    for start in range(0, major_size, 1024):
        end = min(start + 1024, major_size)
        section = slice(pointers[start], pointers[end])
        values = matrix["data"][section]
        indices = matrix["indices"][section]
        if np.any(values < 0) or not np.isfinite(values).all() or np.any(values != np.floor(values)):
            raise ValueError(f"Expected nonnegative integer counts in {matrix.name}")
        if np.any(indices < 0) or np.any(indices >= minor_size):
            raise ValueError(f"Out-of-bounds sparse index in {matrix.name}")
        offsets = pointers[start:end + 1] - pointers[start]
        nonempty = np.flatnonzero(np.diff(offsets))
        major[start + nonempty] = np.add.reduceat(values, offsets[nonempty], dtype=np.int64)
        minor += np.bincount(indices, weights=values, minlength=minor_size).astype(np.int64)
    cells, genes = (minor, major) if column_major else (major, minor)
    if np.any(cells == 0):
        raise ValueError(f"No counts for some cells in {matrix.name}")
    return cells, genes
