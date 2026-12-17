import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

from .download_norman_files import download_norman_files
from .extract_pca_counts import extract_pca_counts


CANDIDATE_PROGRAMS = {
    "late_cell_cycle": ["CCNB1", "BUB1", "PLK1", "TOP2A", "CCNA2", "AURKA"],
    "er_folding_quality_control": ["HSPA5", "HSP90B1", "PDIA4", "HERPUD1", "DNAJB9", "EDEM1"],
}


def candidate_control_coverage(root: Path, norman_dir: Path) -> pd.DataFrame:
    """Measure twelve proposed markers in each frozen S-control lane and in the pooled controls."""
    split = json.loads((root / "results/pair_split/manifest.json").read_text())
    files = download_norman_files(norman_dir)
    for key in ("matrix", "barcodes", "features"):
        with files[key].open("rb") as stream:
            if hashlib.file_digest(stream, "sha256").hexdigest() != split["source_files"][key]["sha256"]:
                raise ValueError(f"Norman {key} digest differs from the split release.")
    counts_path = root / "data/program-panels/k562-review-v1/single-and-control-counts.csv.gz"
    cells = pd.read_csv(counts_path, usecols=["barcode", "condition_role", "gemgroup", "library_umis"])
    controls = cells.loc[cells.condition_role.eq("S_control")].reset_index(drop=True)
    control_digest = hashlib.sha256(("\n".join(sorted(controls.barcode)) + "\n").encode()).hexdigest()
    if control_digest != split["control_pools"]["S"]["barcode_sha256"]:
        raise ValueError("Expected precisely the original S-control barcodes.")
    features = pd.read_csv(files["features"], sep="\t", names=["ensembl_id", "symbol"], keep_default_na=False)
    barcodes = pd.Index(pd.read_csv(files["barcodes"], header=None)[0])
    genes = pd.read_csv(root / "results/rna_pca/genes.csv.gz", keep_default_na=False)
    selected = features.loc[features.symbol.isin(genes.symbol)]
    if not selected.reset_index(drop=True).equals(genes[["ensembl_id", "symbol"]]):
        raise ValueError("Frozen common genes differ from the raw matrix axis.")
    matrix = extract_pca_counts(files["matrix"], features, barcodes, selected, controls)
    positions = pd.Index(genes.symbol)
    targets = set(pd.read_csv(root / "results/pair_split/target-coverage.csv").target)
    primary = set(pd.read_csv(root / "results/rna_pca/marker-coverage.csv").marker)
    groups = [("pooled", np.arange(len(controls))), *controls.groupby("gemgroup").indices.items()]
    rows = []
    for panel, markers in CANDIDATE_PROGRAMS.items():
        for marker in markers:
            if marker not in positions or marker in targets or marker in primary:
                raise ValueError(f"Unexpected overlap or missing candidate {marker}")
            counts = matrix[:, positions.get_loc(marker)].toarray().ravel()
            for lane, ids in groups:
                libraries = int(controls.library_umis.iloc[ids].sum())
                n_detected = int(np.count_nonzero(counts[ids]))
                umis = int(counts[ids].sum())
                rows.append((panel, marker, lane, len(ids), n_detected, umis, libraries,
                             100 * n_detected / len(ids), 1e6 * umis / libraries))
    return pd.DataFrame(rows, columns=["candidate_panel", "marker", "lane", "n_controls", "n_detected",
                                       "marker_umis", "library_umis", "detection_percent", "pseudobulk_cpm"])
