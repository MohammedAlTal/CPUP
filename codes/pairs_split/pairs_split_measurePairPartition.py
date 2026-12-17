import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

from .assign_control_pools import assign_control_pools
from .download_norman_files import download_norman_files
from .pair_measurement_tables import pair_measurement_tables
from .read_norman_metadata import read_norman_metadata
from .selected_marker_umis import selected_marker_umis
from .summarize_norman_counts import summarize_norman_counts


def measure_pair_partition(
    data_dir: Path, split_dir: Path, panel_path: Path, partition: str,
    chunk_size: int = 500_000, freeze_dir: Path | None = None,
) -> tuple[dict[str, pd.DataFrame], dict]:
    """Verify the release and use only the selected pair and control cells to measure four RNA responses."""
    if partition not in {"development", "test"}:
        raise ValueError("Choose a frozen Norman pair partition.")
    if partition == "test":
        if freeze_dir is None:
            raise ValueError("Locked outcomes require verified frozen forecasts.")
        from .verified_v1_freeze import verified_v1_freeze

        verified_v1_freeze(Path(freeze_dir))
    if chunk_size < 1:
        raise ValueError("Use a positive matrix chunk size.")
    pool = "D" if partition == "development" else "T"
    split_dir = Path(split_dir)
    manifest_bytes = (split_dir / "manifest.json").read_bytes()
    if partition == "test" and hashlib.sha256(manifest_bytes).hexdigest() != (
        "b82d16f4f9b58cdd4860937d7f0203e8a085bb6fb6b8eb277aaca588f946ec0a"
    ):
        raise ValueError("Locked evaluation requires the original split and control-pool manifest.")
    manifest = json.loads(manifest_bytes)
    if manifest["version"] != "norman-pairs-v1" or manifest["status"] != "frozen":
        raise ValueError("A frozen norman-pairs-v1 manifest is required.")
    pairs_path = split_dir / "pairs.csv"
    pairs_digest = hashlib.sha256(pairs_path.read_bytes()).hexdigest()
    if (pairs_digest != "fe490d631cd554bb6b6f3ac3565550753de28a14f8f4cbf04114c7beee72ef7e"
            or pairs_digest != manifest["output_sha256"]["pairs.csv"]):
        raise ValueError("Pair assignments differ from the frozen Norman split.")
    panel_bytes = Path(panel_path).read_bytes()
    if hashlib.sha256(panel_bytes).hexdigest() != manifest["signed_panel_sha256"]:
        raise ValueError("Panel definition differs from the frozen split.")
    reviewed = json.loads(panel_bytes)
    panels = [p for p in reviewed["panels"] if p["role"] == "primary"]
    markers = [marker for panel in panels for marker in panel["markers"]]
    if (len(panels) != 4 or len(set(markers)) != len(markers) or len(markers) != 21
            or any(p["aggregation"] != "equal_positive_mean" for p in panels)):
        raise ValueError("Expected the four reviewed primary panels with 21 disjoint, equally weighted markers.")
    assignments = pd.read_csv(pairs_path, dtype={"development_fold": "Int64"})
    keys = ["target_a", "target_b"]
    cohort = assignments.loc[assignments["eligible"] & assignments["split"].eq(partition)].copy()
    if partition == "development":
        cohort["development_fold"] = cohort["development_fold"].astype(int)
    pair_keys = pd.MultiIndex.from_frame(cohort[keys])
    if not pair_keys.is_unique or len(pair_keys) != manifest["pair_counts"][partition]:
        raise ValueError(f"The frozen {partition} keys are incomplete or duplicated.")

    files = download_norman_files(Path(data_dir))
    for role, path in files.items():
        with path.open("rb") as stream:
            digest = hashlib.file_digest(stream, "sha256").hexdigest()
        if digest != manifest["source_files"][role]["sha256"]:
            raise ValueError(f"Unexpected raw data hash for {role}.")
    features, cells = read_norman_metadata(files)
    libraries, _, matrix = summarize_norman_counts(files["matrix"], features, cells, [], chunk_size)
    if matrix != manifest["matrix"]:
        raise ValueError("Raw matrix dimensions or total UMI count differ from the frozen split.")
    pools = assign_control_pools(cells, libraries, seed=4480)
    controls = pools.eq(pool)
    barcodes = cells.loc[controls, "barcode"].sort_values()
    control_digest = hashlib.sha256("".join(b + "\n" for b in barcodes).encode("utf-8")).hexdigest()
    if {"n_cells": len(barcodes), "barcode_sha256": control_digest} != manifest["control_pools"][pool]:
        raise ValueError(f"Reconstructed {pool} control barcodes differ from the frozen reference.")
    in_cohort = pd.MultiIndex.from_frame(cells[keys]).isin(pair_keys)
    treated = cells["guide_pass"] & (libraries > 0) & in_cohort
    if treated.sum() != manifest["retained_double_cells"][partition] or (treated & controls).any():
        raise ValueError(f"{partition} cell count or reference separation differs from the frozen split.")
    keep = treated | controls
    selected = cells.loc[keep, ["barcode", "gemgroup", *keys]].copy()
    if selected["gemgroup"].isna().any() or not selected["barcode"].is_unique:
        raise ValueError("Every selected barcode needs one technical lane and one condition.")
    selected[keys] = selected[keys].fillna("")
    control_role = f"{pool}_control"
    selected["condition_role"] = np.where(treated[keep], partition, control_role)
    selected["library_umis"] = libraries[keep.to_numpy()]
    grouped = selected.groupby(["condition_role", *keys, "gemgroup"], sort=True)
    lanes = grouped.agg(n_cells=("barcode", "size"), library_umis=("library_umis", "sum")).reset_index()
    lookup = np.full(len(cells), -1, dtype=np.int32)
    lookup[selected.index.to_numpy()] = grouped.ngroup().to_numpy(dtype=np.int32)
    sums = selected_marker_umis(files["matrix"], features, lookup, markers, len(lanes), chunk_size)
    if np.any(sums.sum(axis=1) > lanes["library_umis"].to_numpy()):
        raise ValueError("Selected marker counts exceed whole-transcriptome library size.")
    lanes[markers] = sums
    tables = pair_measurement_tables(lanes, cohort, panels, partition)
    stats = {
        f"{partition}_pairs": len(cohort), f"{partition}_cells": int(treated.sum()),
        f"{pool.lower()}_controls": len(barcodes), f"{pool.lower()}_barcode_sha256": control_digest,
        "primary_panels": [p["id"] for p in panels], "marker_count": len(markers),
        "lane_count": int(lanes["gemgroup"].nunique()), "pseudocount_cpm": 0.05,
        "marker_extraction_roles": [partition, control_role], "frozen_pairs_sha256": pairs_digest,
        "verified_geo_sha256": {role: value["sha256"] for role, value in manifest["source_files"].items()},
    }
    return tables, stats
