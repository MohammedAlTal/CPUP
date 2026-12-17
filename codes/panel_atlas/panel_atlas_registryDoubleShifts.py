import hashlib
import json

import numpy as np
import pandas as pd

from .assign_control_pools import assign_control_pools
from .download_norman_files import download_norman_files
from .read_norman_metadata import read_norman_metadata
from .selected_marker_umis import selected_marker_umis
from .summarize_norman_counts import summarize_norman_counts


def registry_double_shifts(root, norman_dir, pairs, genes):
    """Measure lane-matched gene shifts for the frozen development pairs and D controls only."""
    files = download_norman_files(norman_dir)
    frozen = json.loads((root / "results/pair_split/manifest.json").read_text())
    if hashlib.sha256(files["guides"].read_bytes()).hexdigest() != frozen["source_files"]["guides"]["sha256"]:
        raise ValueError("Unexpected Norman guide assignments.")
    features, cells = read_norman_metadata(files)
    totals, _, matrix = summarize_norman_counts(files["matrix"], features, cells, [])
    if matrix != frozen["matrix"]:
        raise ValueError("Norman count dimensions or totals differ from the frozen release.")
    controls = assign_control_pools(cells, totals).eq("D")
    payload = "".join(b + "\n" for b in sorted(cells.loc[controls, "barcode"]))
    if hashlib.sha256(payload.encode()).hexdigest() != frozen["control_pools"]["D"]["barcode_sha256"]:
        raise ValueError("The development reference differs from the original D pool.")
    keys = ["target_a", "target_b"]
    pair_ids = pd.MultiIndex.from_frame(pairs[keys])
    treated = cells.guide_pass & (totals > 0) & pd.MultiIndex.from_frame(cells[keys]).isin(pair_ids)
    keep = treated | controls
    selected = cells.loc[keep, [*keys, "gemgroup"]].copy()
    selected[keys] = selected[keys].fillna("")
    selected["library_umis"] = totals[keep]
    blocks = selected.groupby([*keys, "gemgroup"], sort=True)
    lanes = blocks.library_umis.sum().reset_index()
    groups = np.full(len(cells), -1, dtype=np.int32)
    groups[keep] = blocks.ngroup().to_numpy()
    counts = selected_marker_umis(files["matrix"], features, groups, list(genes), len(lanes), 500000)
    control = lanes.target_a.eq("")
    reference = pd.DataFrame(counts[control], index=lanes.loc[control, "gemgroup"], columns=genes)
    reference = reference.div(lanes.loc[control, "library_umis"].to_numpy(), axis=0)
    libraries = lanes.loc[~control].pivot(index=keys, columns="gemgroup", values="library_umis").fillna(0)
    observed = pd.DataFrame(counts[~control], columns=genes, index=pd.MultiIndex.from_frame(lanes.loc[~control, keys]))
    pooled = observed.groupby(level=keys).sum()
    n_cells = cells.loc[treated].groupby(keys).size().reindex(pair_ids)
    if not np.array_equal(n_cells, pairs.n_cells) or not libraries.index.equals(pair_ids):
        raise ValueError("A development pair or its cell count differs from the frozen release.")
    denominator = libraries.sum(axis=1)
    baseline = libraries.div(denominator, axis=0).dot(reference.loc[libraries.columns])
    actual = pooled.div(denominator, axis=0)
    return np.log2(1e6 * actual + 0.05) - np.log2(1e6 * baseline + 0.05)
