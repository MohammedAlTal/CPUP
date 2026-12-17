import gzip
import hashlib
import json
from pathlib import Path

import pandas as pd

from .variance_measure_cells import variance_measure_cells


def graph_example_cells(root, data_dir, development_cells=None):
    """Extract the previously illustrated DUSP9 and SNAI1 conditions and both reference pools."""
    root = Path(root)
    folder = root / "data/program-panels/k562-review-v1"
    pair_folder = root / "results/pair_split"
    prior = json.loads((root / "results/variance_measurements/manifest.json").read_bytes())
    for name, expected in prior["input_sha256"].items():
        if hashlib.sha256((root / name).read_bytes()).hexdigest() != expected:
            raise ValueError(f"Frozen measurement input changed at {name}.")
    frozen = json.loads((pair_folder / "manifest.json").read_bytes())
    pairs = pd.read_csv(pair_folder / "pairs.csv").query("split=='development'").sort_values(["target_a", "target_b"])
    idx = pd.MultiIndex.from_frame(pairs[["target_a", "target_b"]]).get_loc(("DUSP9", "SNAI1"))
    panels = json.loads((folder / "panels.json").read_bytes())["panels"]
    markers = [g for p in panels if p["role"] == "primary" for g in p["markers"]]
    singles = pd.read_csv(folder / "single-and-control-counts.csv.gz", keep_default_na=False)
    if development_cells is None:
        doubles = variance_measure_cells(Path(data_dir), frozen, pairs, markers)
    else:
        with gzip.open(development_cells, "rb") as stream:
            if hashlib.file_digest(stream, "sha256").hexdigest() != "59eb6008a6726e503a42a6a2d573b6797318478b7a9c71c89d360b648b8f2dd2":
                raise ValueError("Development extract differs from the variance notebook.")
        doubles = pd.read_csv(development_cells, keep_default_na=False)
    singles = singles.loc[singles.single_target.isin(["DUSP9", "SNAI1"]) | singles.condition_role.eq("S_control")]
    doubles = doubles.loc[doubles.condition_id.isin([-1, idx])]
    labeled = [singles.assign(group=singles.single_target.replace("", "S control")),
               doubles.assign(group=doubles.condition_id.map({-1: "D control", idx: "DUSP9 + SNAI1"}))]
    selected = pd.concat(labeled, ignore_index=True)[["barcode", "group", "gemgroup", "library_umis", *markers]]
    if selected.barcode.duplicated().any() or len(selected) != 6025:
        raise ValueError("Unexpected cell IDs for the example.")
    destination = folder / "graph-example-cells.csv.gz"
    selected.sort_values("barcode").to_csv(destination, index=False, compression={"method": "gzip", "mtime": 0})
    return destination
