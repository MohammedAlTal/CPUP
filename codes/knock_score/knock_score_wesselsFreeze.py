import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

WESSELS_PANELS = ("g1s_replication", "glycolytic_enzymes", "myeloid_phagocyte_signature",
                  "cytosolic_ribosomal_proteins")


def wessels_freeze(root: Path, output: Path):
    """Bind the label-only split, eligible markers and protocol before reading double responses."""
    sources = ["mkd/ensemble/wessels-protocol.md", "data/csv/ALL_panels_validated.csv",
               "results/cohort_audit/external-pair-support.csv", "results/wessels_singles/control-roles.csv",
               "results/wessels_singles/panel-qc.csv", "data/h5ad/WesselsSatija2023.h5ad"]
    hashes = {p: hashlib.sha256((root / p).read_bytes()).hexdigest() for p in sources}
    registry = pd.read_csv(root / sources[1], usecols=["dataset", "family", "program", "genes"])
    rows = registry.query("dataset == 'wessels' and family == 'A_manual'").set_index("program")
    panels = {p: rows.loc[p, "genes"].split(";") for p in WESSELS_PANELS}
    qc = pd.read_csv(root / sources[4]).query("family == 'A_manual'").set_index("program")
    sizes = [len(v) for v in panels.values()]
    if (sizes != [4, 9, 15, 76] or len(set().union(*panels.values())) != sum(sizes)
            or qc.loc[list(panels), "eligible_genes"].tolist() != sizes):
        raise ValueError("Panel membership or S-control support changed.")
    inventory = pd.read_csv(root / sources[2]).query("dataset == 'wessels'")
    eligible = inventory[["n_cells", "single_a_cells", "single_b_cells"]].min(axis=1).ge(30)
    if not eligible.equals(inventory.eligible):
        raise ValueError("Support decisions changed.")
    keys = ["target_a", "target_b"]
    pairs = inventory.loc[eligible, keys + ["n_cells", "single_a_cells", "single_b_cells"]].sort_values(keys)
    if len(pairs) != 136 or pairs.duplicated(keys).any() or not (pairs.target_a < pairs.target_b).all():
        raise ValueError("The expected 136 canonical Wessels pairs are missing.")
    pairs["development_fold"] = np.random.default_rng(4549).permutation(np.arange(len(pairs)) % 5 + 1)
    payload = {"pairs.csv": pairs.to_csv(index=False), "panels.json": json.dumps(panels, indent=2) + "\n"}
    hashes_out = {name: hashlib.sha256(value.encode()).hexdigest() for name, value in payload.items()}
    payload["manifest.json"] = json.dumps({"inputs": hashes, "frozen": hashes_out, "seed": 4549}, indent=2) + "\n"
    output.mkdir(parents=True, exist_ok=True)
    for name, value in payload.items():
        if (output / name).exists() and (output / name).read_text() != value:
            raise ValueError("An existing Wessels freeze differs. Use a separate version.")
    for name, value in payload.items():
        if not (output / name).exists():
            (output / name).write_text(value)
    return pairs.reset_index(drop=True), panels
