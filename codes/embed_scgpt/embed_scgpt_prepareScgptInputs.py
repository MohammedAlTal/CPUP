import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd
from scipy import sparse

from .download_norman_files import download_norman_files
from .extract_pca_counts import extract_pca_counts


PCA_MANIFEST_SHA256 = "f6a7dc9a7eafdd9af4c905e578a223a0655f9fdcbb47ac9e6a95c16f45d2d4b1"
CSR_SHA256 = "bf935a145fe77ae020e200735d06d072354d3542f2480442a1a4f32a6c5fa31b"
SLICE_FILE = "counts-80635737e04433354e5a51ab8739b4c6896861a2e91221c3d77ac9130855ba1c.npz"
REFERENCE_FILES = {
    "cells": "cells.csv", "genes": "genes.csv.gz", "scores": "ucell-scores.csv.gz",
    "inner_folds": "inner-target-folds.csv", "pca_shifts": "target-shifts.csv",
    "pca_metrics": "program-metrics.csv", "pca_relationships": "program-relationships.csv",
}


def prepare_scgpt_inputs(data_dir: Path, pca_dir: Path, work_dir: Path) -> dict:
    """Verify the frozen RNA/PCA reference and reconstruct its exact sparse count matrix."""
    data_dir, pca_dir, work_dir = map(Path, (data_dir, pca_dir, work_dir))
    manifest_bytes = (pca_dir / "manifest.json").read_bytes()
    if hashlib.sha256(manifest_bytes).hexdigest() != PCA_MANIFEST_SHA256:
        raise ValueError("The RNA/PCA reference manifest differs from the frozen pilot.")
    manifest = json.loads(manifest_bytes)
    tables = {}
    for name, filename in REFERENCE_FILES.items():
        path = pca_dir / filename
        if hashlib.sha256(path.read_bytes()).hexdigest() != manifest["sha256"][filename]:
            raise ValueError(f"RNA/PCA reference digest mismatch for {filename}")
        tables[name] = pd.read_csv(path, keep_default_na=False)
    cells, genes = tables["cells"], tables["genes"]
    if not cells.barcode.equals(tables["scores"].pop("barcode")):
        raise ValueError("Reference score and cell axes disagree.")
    work_dir.mkdir(parents=True, exist_ok=True)
    cache = work_dir / SLICE_FILE
    prior_cache = work_dir.parent / "pca-pilot" / SLICE_FILE
    existing = next((path for path in (cache, prior_cache) if path.is_file()), None)
    if existing is not None:
        counts = sparse.load_npz(existing)
    else:
        print("Rebuilding the frozen cohort from the public GEO release.", flush=True)
        files = download_norman_files(data_dir)
        for key, digest in manifest["provenance"]["geo_sha256"].items():
            with files[key].open("rb") as stream:
                if hashlib.file_digest(stream, "sha256").hexdigest() != digest:
                    raise ValueError(f"Unexpected GEO digest for {key}")
        features = pd.read_csv(files["features"], sep="\t", names=["ensembl_id", "symbol"],
                               dtype=str, keep_default_na=False)
        selected = features[features.symbol.isin(genes.symbol)]
        if not selected.reset_index(drop=True).equals(genes[["ensembl_id", "symbol"]]):
            raise ValueError("Frozen genes do not match the GEO feature axis.")
        barcodes = pd.Index(pd.read_csv(files["barcodes"], header=None, dtype=str)[0])
        counts = extract_pca_counts(files["matrix"], features, barcodes, selected, cells)
    if (counts.format != "csr" or not counts.has_canonical_format
            or counts.shape != (len(cells), len(genes)) or counts.dtype != np.int32
            or counts.nnz != manifest["provenance"]["nonzero_counts"]):
        raise ValueError("Unexpected sparse matrix axes, dtype or entries in the PCA slice.")
    digest = hashlib.sha256()
    for values in (counts.shape, counts.indptr, counts.indices, counts.data):
        digest.update(np.asarray(values, dtype="<i4"))
    if digest.hexdigest() != CSR_SHA256:
        raise ValueError("Sparse counts differ from the frozen RNA/PCA input.")
    if existing is None:
        with TemporaryDirectory(dir=work_dir) as temporary:
            staged = Path(temporary) / SLICE_FILE
            sparse.save_npz(staged, counts)
            staged.replace(cache)
    return {**tables, "counts": counts, "provenance": {
        "pca_manifest_sha256": PCA_MANIFEST_SHA256, "counts_csr_sha256": CSR_SHA256,
        "geo_matrix_sha256": manifest["provenance"]["matrix_sha256"],
        "reference_sha256": {f: manifest["sha256"][f] for f in REFERENCE_FILES.values()},
    }}
