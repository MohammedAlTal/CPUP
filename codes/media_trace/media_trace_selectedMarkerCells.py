from hashlib import sha256
import json

import h5py
import pandas as pd

from ..knockdown_replication.knockdown_cells import knockdown_cells
from ..knockdown_replication.knockdown_marker_counts import knockdown_marker_counts
from ..response_half_mask import response_half_mask


def selected_marker_cells(root, raw_path, geo, pairs, events):
    """Reproduce the original partition before reading counts for the two doubles, their parents and references."""
    controls = pd.read_csv(root / "results/wessels_singles/control-roles.csv")
    endpoints = pd.read_csv(root / "results/shared_panel_freeze/endpoints.csv").query("role == 'primary'")
    register = pd.read_csv(root / "results/shared_panel_freeze/markers.csv")
    primary = register.loc[register.program_id.isin(endpoints.program_id)]
    markers = primary.loc[primary.program_id.isin(events.program_id)]
    receipt = json.loads((root / "results/knockdown_replication/measurement-manifest.json").read_text())
    targets = set(p for pair in events.pair_id for p in pair.split("+"))
    with h5py.File(raw_path, "r") as handle:
        meta, support, _ = knockdown_cells(handle, pairs, controls)
        by_barcode = meta.sort_values("barcode")
        strata = ["condition_role", "condition", "construct", "gemgroup"]
        first = response_half_mask(len(by_barcode), by_barcode.groupby(strata, sort=True).indices.values(), 4500)
        for half, mask in [("A", first), ("B", ~first)]:
            digest = sha256("".join(by_barcode.loc[mask, "barcode"] + "\n").encode()).hexdigest()
            if digest != receipt["partitions"][f"4500-{half}"]["sorted_barcode_sha256"]:
                raise ValueError("The selected reference halves differ from the frozen barcode partition.")
        meta["half_a"] = pd.Series(first, index=by_barcode.index).reindex(meta.index)
        keep = (meta.condition_role.isin(["S_control", "D_control"])
                | meta.condition.isin(set(events.pair_id) | targets))
        cells, counts, genes = knockdown_marker_counts(handle, geo, meta.loc[keep], support.index, primary)
    positions = genes.isin(markers.stable_gene_id)
    return cells, counts[:, positions], genes[positions], markers
