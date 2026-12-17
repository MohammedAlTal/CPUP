import hashlib
import json
import logging
import platform
import resource
import sys
import time
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

from .assign_control_pools import assign_control_pools
from .build_marker_review import build_marker_review
from .download_norman_files import download_norman_files
from .norman_release import CONTROL_CONSTRUCTS, GEO_BASE_URL
from .read_candidate_programs import read_candidate_programs
from .read_norman_metadata import read_norman_metadata
from .summarize_norman_counts import summarize_norman_counts
from .summarize_program_coverage import summarize_program_coverage
from .write_panel_review import write_panel_review


def audit_norman_panel(
    atlas_path: Path, data_dir: Path, output_dir: Path, chunk_size: int = 500_000,
) -> dict[str, Path]:
    """Read the selected markers, stream the GEO counts, and report coverage in the S controls."""
    started = time.monotonic()
    logger = logging.getLogger("cdse_panel")
    candidates = read_candidate_programs(atlas_path)
    files = download_norman_files(data_dir)
    features, cells = read_norman_metadata(files)
    logger.info("Reading %s in chunks of %s entries", files["matrix"], f"{chunk_size:,}")
    libraries, marker_counts, matrix = summarize_norman_counts(
        files["matrix"], features, cells, candidates["marker"], chunk_size,
    )
    pools = assign_control_pools(cells, libraries, seed=4480)
    markers = build_marker_review(candidates, features, cells, libraries, marker_counts, pools)
    programs = summarize_program_coverage(markers)
    controls = cells.loc[pools.ne(""), ["barcode", "gemgroup", "construct"]].copy()
    controls["pool"] = pools.loc[controls.index]
    inputs = {}
    for key, source in files.items():
        with source.open("rb") as stream:
            digest = hashlib.file_digest(stream, "sha256").hexdigest()
        inputs[key] = {"url": GEO_BASE_URL + source.name, "bytes": source.stat().st_size, "sha256": digest}
    max_rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    manifest = {
        "release": "GSE133344 filtered", "inputs": inputs, "matrix": matrix,
        "candidate_source": "PROGRAMS_K562", "candidate_programs": list(programs["program_id"]),
        "candidate_table_sha256": hashlib.sha256(candidates.to_csv(index=False).encode()).hexdigest(),
        "guide_assigned": int(cells["guide_identity"].notna().sum()),
        "guide_pass_positive_library": int((cells["guide_pass"] & (libraries > 0)).sum()),
        "controls": sorted(CONTROL_CONSTRUCTS), "seed": 4480,
        "pool_sizes": {role: int(pools.eq(role).sum()) for role in ("S", "D", "T")},
        "s_total_umis": int(libraries[pools.eq("S").to_numpy()].sum()),
        "thresholds": {"minimum_cpm": 1, "minimum_percent_cells": 5, "minimum_eligible_markers": 4},
        "chunk_size": chunk_size, "platform": platform.platform(), "python": platform.python_version(),
        "pandas": pd.__version__, "numpy": np.__version__,
        "elapsed_seconds_through_counts_and_checksums": round(time.monotonic() - started, 2),
        "process_peak_rss_mib": round(max_rss / (1024 ** 2 if sys.platform == "darwin" else 1024), 2),
    }
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output_dir) as temp:
        staging = Path(temp)
        results = write_panel_review(staging, markers, programs, pools)
        results["pools"] = staging / "control_pools.csv"
        controls.to_csv(results["pools"], index=False)
        results["manifest"] = staging / "audit_manifest.json"
        results["manifest"].write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
        for path in results.values():
            path.replace(output_dir / path.name)
    return {key: output_dir / path.name for key, path in results.items()}
