import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse

from .download_norman_files import download_norman_files
from .extract_pca_counts import extract_pca_counts


def panel_registry_counts(root: Path, norman_dir: Path) -> tuple[pd.DataFrame, sparse.csr_matrix, pd.DataFrame]:
    """Restrict verified raw counts to the original singles and S controls and qualify genes by S alone."""
    release = root / "data/program-panels/k562-review-v1"
    manifest = json.loads((release / "manifest.json").read_text())
    files = download_norman_files(norman_dir)
    frozen = release / "single-and-control-counts.csv.gz"
    for path in (frozen, files["features"], files["barcodes"], files["matrix"]):
        record = manifest["files" if path == frozen else "inputs"][path.name]
        with path.open("rb") as stream:
            if hashlib.file_digest(stream, "sha256").hexdigest() != record["sha256"]:
                raise ValueError(f"Unexpected source digest for {path.name}")
    columns = ["barcode", "condition_role", "gemgroup", "construct", "single_target", "library_umis"]
    cells = pd.read_csv(frozen, usecols=columns, keep_default_na=False).sort_values("barcode").reset_index(drop=True)
    controls = cells.condition_role.eq("S_control")
    cells["condition"] = np.where(controls, cells.construct, cells.single_target)
    targets = set(cells.loc[~controls, "single_target"])
    # Include the authors' feature mappings documented in interventions-and-controls.md.
    targets.update({"FOXL2NB", "CBARP", "RP5-862P8.2", "RHOXF2B"})
    genes = pd.read_csv(files["features"], sep="\t", names=["ensembl_id", "symbol"], keep_default_na=False)
    barcodes = pd.Index(pd.read_csv(files["barcodes"], header=None)[0])
    unique = genes.loc[~genes.symbol.duplicated(keep=False) & ~genes.symbol.isin(targets)]
    counts = extract_pca_counts(files["matrix"], genes, barcodes, unique, cells)
    reference = counts[controls.to_numpy()]
    coverage = pd.DataFrame({
        "detection_percent": 100 * reference.getnnz(axis=0) / len(cells.loc[controls]),
        "cpm": 1e6 * np.asarray(reference.sum(axis=0)).ravel() / cells.loc[controls, "library_umis"].sum(),
    }, index=unique.symbol)
    rules = manifest["reference"]
    keep = (coverage.detection_percent >= rules["minimum_detection_percent"]) & (coverage.cpm >= rules["minimum_cpm"])
    return cells, counts[:, keep.to_numpy()], coverage.loc[keep]
