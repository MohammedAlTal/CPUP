import h5py
import numpy as np


def design_column(group: h5py.Group, key: str) -> np.ndarray:
    """Decode a named observation annotation in legacy or current AnnData categorical format."""
    field = group[key]
    categories = None
    if isinstance(field, h5py.Group):
        if {"codes", "categories"} <= set(field.keys()):
            codes = field["codes"][:]
            categories = field["categories"].asstr()[:]
        else:
            raise ValueError(f"Unrecognized categorical encoding in {field.name}")
    elif "__categories" in group and key in group["__categories"]:
        codes = field[:]
        categories = group["__categories"][key].asstr()[:]
    elif h5py.check_string_dtype(field.dtype) is not None:
        return field.asstr()[:]
    else:
        return field[:]
    if np.any(codes >= len(categories)) or np.any(codes < -1):
        raise ValueError(f"Invalid categorical code in {field.name}")
    return np.where(codes >= 0, categories[np.maximum(codes, 0)], None)
