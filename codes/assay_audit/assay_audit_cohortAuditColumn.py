import h5py
import numpy as np


def cohort_audit_column(handle: h5py.File, key: str) -> np.ndarray:
    """Decode a required metadata field from a current or legacy H5AD file."""
    field = handle[key]
    if isinstance(field, h5py.Group):
        codes = field["codes"][:]
        levels = field["categories"]
    elif "categories" in field.attrs:
        codes = field[:]
        levels = handle[field.attrs["categories"]]
    else:
        return field.asstr()[:] if h5py.check_string_dtype(field.dtype) else field[:]
    if np.any(codes < 0) or np.any(codes >= len(levels)):
        raise ValueError(f"Missing or invalid category in {key}")
    return levels.asstr()[:][codes]
