from pathlib import Path

import h5py
import pandas as pd

from .control_gene_qc import control_gene_qc
from .screen_sources import screen_sources
from .selected_marker_counts import selected_marker_counts


def review_inputs(root: Path, source_dir: Path, archive: Path):
    """Resolve all shared candidates and collect independently auditable input data for each screen."""
    candidate_path = root / "results/shared_program_definitions/definitions.csv"
    definitions = pd.read_csv(candidate_path, keep_default_na=False)
    if len(definitions) != 39 or definitions.program_id.duplicated().any():
        raise ValueError("Expected the 39 distinct shared manual programs.")
    candidates = set(definitions.shared_markers.str.split("|", regex=False).explode())
    screens, qc = {}, []
    for name, filename in [("norman", "norman_2019_raw.h5ad"), ("wessels", "WesselsSatija2023.h5ad")]:
        with h5py.File(source_dir / filename, "r") as handle:
            cells, genes, targets = screen_sources(root, name, handle, archive)
            cells, counts, mapped, digest = selected_marker_counts(handle["X"], cells, genes, candidates)
        qc.append(control_gene_qc(name, cells, genes, mapped, counts, candidates, targets))
        screens[name] = (cells, counts, mapped, digest)
    return definitions, pd.concat(qc, ignore_index=True), screens
