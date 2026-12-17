import hashlib
from pathlib import Path

import numpy as np
import pandas as pd

from .assign_control_pools import assign_control_pools
from .download_norman_files import download_norman_files
from .read_norman_metadata import read_norman_metadata
from .selected_marker_umis import selected_marker_umis
from .summarize_norman_counts import summarize_norman_counts


def variance_measure_cells(data_dir: Path, frozen: dict, pairs: pd.DataFrame, markers: list[str]) -> pd.DataFrame:
    """Extract individual marker counts and whole libraries for development doubles and D controls."""
    files = download_norman_files(data_dir)
    for key, path in files.items():
        with path.open("rb") as stream:
            if hashlib.file_digest(stream, "sha256").hexdigest() != frozen["source_files"][key]["sha256"]:
                raise ValueError(f"Unexpected GEO file for {key}.")
    features, cells = read_norman_metadata(files)
    libraries, _, matrix = summarize_norman_counts(files["matrix"], features, cells, [])
    if matrix != frozen["matrix"]:
        raise ValueError("Raw library sizes differ from the original Norman release.")
    controls = assign_control_pools(cells, libraries, seed=4480).eq("D")
    keys = ["target_a", "target_b"]
    pair_index = pd.MultiIndex.from_frame(pairs[keys])
    indices = pair_index.get_indexer(pd.MultiIndex.from_frame(cells[keys]))
    treated = cells.guide_pass & (libraries > 0) & (indices >= 0)
    counts = np.bincount(indices[treated], minlength=len(pairs))
    if not np.array_equal(counts, pairs.n_cells) or (treated & controls).any():
        raise ValueError("Unexpected development pair support or overlap with D controls.")
    keep = treated | controls
    selected = cells.loc[keep, ["barcode", "gemgroup", "construct", "guide_identity"]].copy()
    selected["condition_id"] = indices[keep]
    selected["library_umis"] = libraries[keep]
    lookup = np.full(len(cells), -1, dtype=np.int32)
    lookup[keep] = np.arange(len(selected))
    selected[markers] = selected_marker_umis(files["matrix"], features, lookup, markers, len(selected), 500000)
    return selected.sort_values("barcode").reset_index(drop=True)
