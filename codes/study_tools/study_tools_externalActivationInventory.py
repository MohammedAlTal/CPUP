import hashlib
from io import BytesIO
from pathlib import Path
import subprocess

import pandas as pd


GEO_DIRECTORY = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE220nnn/GSE220974/suppl/"
GEO_DIGESTS = {
    "GSE220974_K562_cell_metadata.csv.gz": "90cf4cafdd038c7fd563060e4b6cd7efb656b5b0fb047042e9e676bdc73da1bb",
    "GSE220974_RNA_features.tsv.gz": "a26e098b001c1d23acf9a3f0dfe5ca77879d8a68198adbc6d62dd9414861ca64",
}


def external_activation_inventory(root: Path) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    """Count external single-activation labels and map the signed Norman markers to the external gene axis."""
    blobs = {}
    for filename, expected in GEO_DIGESTS.items():
        data = subprocess.check_output(["curl", "--fail", "--silent", "--show-error", "--location",
                                        "--connect-timeout", "15", "--max-time", "90", "--retry", "2",
                                        GEO_DIRECTORY + filename])
        if hashlib.sha256(data).hexdigest() != expected:
            raise ValueError(f"Unexpected GSE220974 file digest for {filename}")
        blobs[filename] = BytesIO(data)
    cells = pd.read_csv(blobs["GSE220974_K562_cell_metadata.csv.gz"], compression="gzip",
                        usecols=["cell", "guide_group2"], keep_default_na=False)
    if not cells.cell.is_unique:
        raise ValueError("External cell identifiers must be unique.")
    features = pd.read_csv(blobs["GSE220974_RNA_features.tsv.gz"], compression="gzip", sep="\t", header=None,
                           keep_default_na=False)
    labels = cells.guide_group2
    # Coding-gene labels in this release use SYMBOL-a, whereas enhancer labels contain an extra hyphen.
    singles = labels[labels.str.fullmatch(r"[A-Za-z0-9]+-a")].str.removesuffix("-a")
    counts = singles.value_counts().sort_index().rename_axis("target").reset_index(name="external_single_cells")
    targets = set(pd.read_csv(root / "results/pair_split/target-coverage.csv").target)
    counts["has_norman_single"] = counts.target.isin(targets)
    markers = pd.read_csv(root / "results/rna_pca/marker-coverage.csv")[["panel_id", "marker"]]
    markers["external_feature_rows"] = markers.marker.map(features[1].value_counts()).fillna(0).astype(int)
    summary = {"dataset": "GSE220974", "files_sha256": GEO_DIGESTS, "retained_cells": len(cells),
               "non_targeting_cells": int(labels.eq("Non-Targeting").sum()),
               "activation_single_targets": len(counts), "matched_norman_targets": int(counts.has_norman_single.sum())}
    return counts, markers, summary
