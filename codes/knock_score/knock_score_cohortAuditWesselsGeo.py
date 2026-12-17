import hashlib
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

from .cohort_audit_column import cohort_audit_column


def cohort_audit_wessels_geo(handle: h5py.File, metadata: Path) -> dict:
    """Check the supplied Wessels annotations against the original GEO metadata by barcode."""
    reference = pd.read_csv(metadata, sep="\t", index_col=0)
    reference.index = reference.index.str.removesuffix("-1")
    barcodes = pd.Index(cohort_audit_column(handle, "obs/cell_barcode"))
    same_barcodes = reference.index.sort_values().equals(barcodes.sort_values())
    if not reference.index.is_unique or not barcodes.is_unique or not same_barcodes:
        raise ValueError("The Wessels barcode sets differ.")
    reference = reference.loc[barcodes]
    reference["GenePair"] = reference["GenePair"].str.replace(r"^NT_|_NT$", "", regex=True).replace("NT", "control")
    columns = {
        "nCount_RNA": "ncounts", "nFeature_RNA": "ngenes", "Guide.Class": "Guide.Class",
        "GenePair": "perturbation", "TenX.Lane": "10X_lane", "CRISPR.Array": "CRISPRcas13_Array",
    }
    for original, local in columns.items():
        if not np.array_equal(reference[original], cohort_audit_column(handle, "obs/" + local)):
            raise ValueError(f"Wessels metadata disagree for {original}.")
    return {
        "sha256": hashlib.sha256(metadata.read_bytes()).hexdigest(),
        "matched_barcodes": len(reference),
        "matched_fields": columns,
    }
