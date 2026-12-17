from collections.abc import Sequence
import gzip
import hashlib
import io
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

from .assign_control_pools import assign_control_pools
from .download_norman_files import download_norman_files
from .read_norman_metadata import read_norman_metadata
from .summarize_norman_counts import summarize_norman_counts
from .summarize_reference_markers import summarize_reference_markers


def prepare_next_step_inputs(
    data_dir: Path, output_dir: Path, marker_symbols: Sequence[str], chunk_size: int = 500_000,
) -> tuple[pd.DataFrame, Path, dict]:
    """Export raw single and S-control marker counts with all-gene library sizes and baseline evidence."""
    symbols = list(marker_symbols)
    metadata_columns = [
        "barcode", "gemgroup", "construct", "guide_identity", "single_target",
        "condition_role", "library_umis",
    ]
    if isinstance(marker_symbols, str) or not symbols or len(set(symbols)) != len(symbols):
        raise ValueError("Supply a nonempty sequence of distinct marker symbols.")
    if set(symbols).intersection(metadata_columns):
        raise ValueError("A marker name collides with a cell metadata column.")

    files = download_norman_files(data_dir)
    features, cells = read_norman_metadata(files)
    matches = features["symbol"].value_counts().reindex(symbols, fill_value=0)
    invalid = matches[matches.ne(1)]
    if not invalid.empty:
        raise ValueError(f"Expected one GEO feature per marker. Matches by symbol: {invalid.to_dict()}")
    libraries, marker_counts, matrix_stats = summarize_norman_counts(
        files["matrix"], features, cells, symbols, chunk_size=chunk_size,
    )
    pools = assign_control_pools(cells, libraries, seed=4480)
    singles = (
        cells["guide_pass"] & (libraries > 0) & cells["target_a"].notna() & cells["target_b"].isna()
    )
    selected = singles | pools.eq("S")
    rows = cells.loc[selected, ["barcode", "gemgroup", "construct", "guide_identity"]].copy()
    rows["single_target"] = cells.loc[selected, "target_a"].fillna("")
    rows["condition_role"] = np.where(singles[selected], "single", "S_control")
    rows["library_umis"] = libraries[selected.to_numpy()]
    rows = rows.join(marker_counts.loc[selected, symbols], validate="one_to_one")
    if not singles.any() or rows["gemgroup"].isna().any():
        raise ValueError("The extract needs single-target cells and a known lane for every row.")
    evidence = summarize_reference_markers(features, cells, libraries, marker_counts, pools)

    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    destination = output_dir / "single-and-control-counts.csv.gz"
    with TemporaryDirectory(dir=output_dir) as pending:
        temporary = Path(pending) / destination.name
        with temporary.open("wb") as raw:
            with gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0, compresslevel=4) as gz:
                with io.TextIOWrapper(gz, encoding="utf-8", newline="") as text:
                    rows.to_csv(text, index=False, lineterminator="\n", chunksize=10_000)
        with temporary.open("rb") as raw:
            digest = hashlib.file_digest(raw, "sha256").hexdigest()
        temporary.replace(destination)
    stats = {
        "matrix": matrix_stats, "marker_count": len(symbols), "row_count": len(rows),
        "single_cells": int(singles.sum()), "single_targets": int(cells.loc[singles, "target_a"].nunique()),
        "s_controls": int(pools.eq("S").sum()), "s_total_umis": int(evidence["total_s_library_umis"].iat[0]),
        "seed": 4480, "sha256": digest, "bytes": destination.stat().st_size,
    }
    return evidence, destination, stats
