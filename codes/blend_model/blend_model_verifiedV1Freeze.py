import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

from .v1_release_files import FROZEN_INPUTS, MODELS, PRIMARY, v1_release_files


def verified_v1_freeze(freeze_dir: Path) -> dict:
    """Verify the freeze receipt, file bytes, model parameters and complete outcome-free forecasts."""
    freeze_dir = Path(freeze_dir)
    manifest_bytes = (freeze_dir / "manifest.json").read_bytes()
    digest = hashlib.sha256(manifest_bytes).hexdigest()
    receipt = freeze_dir.with_suffix(".sha256").read_text().strip()
    if receipt != digest:
        raise ValueError("The model-freeze manifest differs from its saved receipt.")
    manifest = json.loads(manifest_bytes)
    if (manifest["version"] != "norman-ensemble-v1" or manifest["state"] != "frozen-before-test"
            or manifest["inputs"] != FROZEN_INPUTS or manifest["models"] != list(MODELS)
            or manifest["sha256"] != v1_release_files(freeze_dir)):
        raise ValueError("Frozen model parameters, forecasts or provenance differ from their release.")
    forecasts = pd.read_csv(freeze_dir / "locked-predictions.csv")
    keys = ["target_a", "target_b", "panel_id"]
    inputs = ["scale", "single_a_score", "single_b_score"]
    if (set(forecasts.columns) != set(keys + inputs + list(MODELS)) or len(forecasts) != 108
            or forecasts[keys].isna().any().any() or forecasts.duplicated(keys).any()
            or set(forecasts["panel_id"]) != set(PRIMARY)
            or not forecasts.groupby(keys[:2]).size().eq(4).all()
            or not np.isfinite(forecasts[[*inputs, *MODELS]].to_numpy()).all()
            or forecasts["scale"].le(0).any()):
        raise ValueError("The forecast table must contain four finite, outcome-free rows for each of 27 pairs.")
    for filename in ("weights.csv", "ridge-fits.csv"):
        table = pd.read_csv(freeze_dir / filename)
        if (len(table) != 24 or table.duplicated(["panel_id", "outer_fold"]).any()
                or set(table["panel_id"]) != set(PRIMARY) or set(table["outer_fold"]) != set(range(6))):
            raise ValueError(f"Missing fold or final parameters in {filename}.")
    return {**manifest, "freeze_sha256": digest}
