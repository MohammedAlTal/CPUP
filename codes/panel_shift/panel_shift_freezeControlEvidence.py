from pathlib import Path

import h5py
import pandas as pd

from .control_gene_qc import control_gene_qc
from .screen_sources import screen_sources
from .selected_marker_counts import selected_marker_counts


def freeze_control_evidence(root: Path, archive: Path, genes_by_screen: dict) -> pd.DataFrame:
    """Measure candidate RNA in S controls and exclude target symbols and their alternative IDs across screens."""
    frames, target_ids, target_symbols = [], set(), set()
    for name, file in [("norman", "norman_2019_raw.h5ad"), ("wessels", "WesselsSatija2023.h5ad")]:
        with h5py.File(root / "data/h5ad" / file, "r") as handle:
            cells, features, targets = screen_sources(root, name, handle, archive)
            if not features.feature_id.is_unique:
                raise ValueError(f"Duplicated stable feature IDs in {name}")
            target_symbols.update(targets)
            target_ids.update(features.loc[features.gene.isin(targets), "feature_id"])
            reference = cells.loc[cells.condition_role.eq("S_control")]
            cells, counts, mapped, _ = selected_marker_counts(handle["X"], reference, features, genes_by_screen[name])
        frames.append(control_gene_qc(name, cells, features, mapped, counts, genes_by_screen[name], targets))
    qc = pd.concat(frames, ignore_index=True)
    qc["is_screen_target"] |= qc.gene.isin(target_symbols) | qc.feature_ids.isin(target_ids)
    return qc
