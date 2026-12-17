import base64
import gzip
import hashlib
import json
from io import BytesIO
from pathlib import Path
from zipfile import ZipFile

import pandas as pd

from .variance_measure_cli import INPUT_SHA256


def error_norman_cells(root: Path, reference: dict):
    """Read the verified development-only extract and check all S and D reference barcodes."""
    source = root / "notebooks/review_norman_variance.ipynb"
    nb = json.loads(source.read_bytes())
    text = "".join(nb["cells"][1]["source"])
    payload = base64.b64decode(text.split('"""')[1])
    if hashlib.sha256(payload).hexdigest() != "4a8b3bf4e6a32c5008815dc13a5a24f85d3b368d862a281f897a9c894652f8e0":
        raise ValueError("The frozen development snapshot changed.")
    with ZipFile(BytesIO(payload)) as archive:
        extracted = gzip.decompress(archive.read("counts/development.csv.gz"))
    if hashlib.sha256(extracted).hexdigest() != "59eb6008a6726e503a42a6a2d573b6797318478b7a9c71c89d360b648b8f2dd2":
        raise ValueError("The development cells do not match the original release.")
    panel_dir = Path("data/program-panels/k562-review-v1")
    inputs = [panel_dir / "panels.json", panel_dir / "single-and-control-counts.csv.gz",
              Path("results/pair_split/manifest.json")]
    for path in inputs:
        if hashlib.sha256((root / path).read_bytes()).hexdigest() != INPUT_SHA256[path.as_posix()]:
            raise ValueError(f"Unexpected frozen source {path}.")
    panels = {p["id"]: p["markers"] for p in json.loads((root / inputs[0]).read_bytes())["panels"]
              if p["role"] == "primary"}
    if list(panels) != list(reference["panels"]):
        raise ValueError("Unexpected marker list order.")
    singles = pd.read_csv(root / inputs[1], keep_default_na=False)
    singles["condition_id"] = pd.Index(reference["targets"]).get_indexer(singles.single_target)
    doubles = pd.read_csv(BytesIO(extracted), keep_default_na=False)
    pools = json.loads((root / inputs[2]).read_bytes())["control_pools"]
    if (not singles.condition_role.eq("single").equals(singles.condition_id.ge(0))
            or not set(singles.barcode).isdisjoint(doubles.barcode)):
        raise ValueError("The parent and double cell pools are not distinct.")
    for role, table in (("S", singles), ("D", doubles)):
        table.sort_values("barcode", inplace=True, ignore_index=True)
        controls = table.loc[table.condition_id.eq(-1), "barcode"]
        digest = hashlib.sha256("".join(b + "\n" for b in controls).encode()).hexdigest()
        if table.barcode.duplicated().any() or pools[role] != {"n_cells": len(controls), "barcode_sha256": digest}:
            raise ValueError(f"Invalid cell set for {role}.")
    return singles, doubles, panels
