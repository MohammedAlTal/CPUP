import hashlib
from pathlib import Path

import pandas as pd

from .assign_control_pools import assign_control_pools
from .assign_pair_partitions import assign_pair_partitions
from .download_norman_files import download_norman_files
from .norman_pair_inventory import norman_pair_inventory
from .norman_release import GEO_BASE_URL
from .read_norman_metadata import read_norman_metadata
from .summarize_norman_counts import summarize_norman_counts
from .summarize_pair_targets import summarize_pair_targets


def norman_pair_split(
    data_dir: Path, chunk_size: int = 500_000,
) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    """Use guide metadata and whole-cell library totals to select, partition and summarize Norman gene pairs."""
    files = download_norman_files(Path(data_dir))
    features, cells = read_norman_metadata(files)
    libraries, _, matrix_stats = summarize_norman_counts(files["matrix"], features, cells, [], chunk_size)
    candidates, singles = norman_pair_inventory(cells, libraries)
    pairs = assign_pair_partitions(candidates)
    targets = summarize_pair_targets(pairs, singles)
    pools = assign_control_pools(cells, libraries, seed=4480)
    control_reference = {}
    for pool in ("S", "D", "T"):
        barcodes = cells.loc[pools.eq(pool), "barcode"].sort_values()
        payload = "".join(barcode + "\n" for barcode in barcodes).encode("utf-8")
        control_reference[pool] = {"n_cells": len(barcodes), "barcode_sha256": hashlib.sha256(payload).hexdigest()}
    sources = {}
    for role, path in files.items():
        with path.open("rb") as handle:
            sources[role] = {"sha256": hashlib.file_digest(handle, "sha256").hexdigest(),
                             "url": GEO_BASE_URL + path.name, "bytes": path.stat().st_size}
    stats = {
        "source_files": sources, "matrix": matrix_stats, "control_pools": control_reference,
        "minimum_pair_cells": 30, "minimum_single_cells_per_parent": 30,
        "test_fraction": 0.20, "test_seed": 4480, "development_folds": 5, "fold_seed": 4481,
        "candidate_pairs": len(pairs), "eligible_pairs": int(pairs["eligible"].sum()),
        "pair_counts": pairs["split"].value_counts().to_dict(),
        "retained_double_cells": pairs.groupby("split")["n_cells"].sum().to_dict(),
        "target_membership_counts": targets["set_membership"].value_counts().to_dict(),
        "development_fold_counts": {
            str(fold): int(n) for fold, n in pairs["development_fold"].value_counts().sort_index().items()
        },
        "guide_qc_cells": int(cells["guide_pass"].sum()),
        "guide_qc_zero_library_cells": int((cells["guide_pass"] & (libraries == 0)).sum()),
    }
    return pairs, targets, stats
