import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

from .ensemble_display import PRIMARY_PROGRAMS


REFERENCE_SHA256 = "d1d1f951decf9fb7b15b3c2272cc085897feaa2b17048c3879f04553ab67c47f"


def variance_inputs(results: Path):
    """Verify the bootstrap receipt and align every measurement to the archived development forecast."""
    reference = results / "v1_freeze/development-predictions.csv"
    data = results / "variance_measurements/measurements.npz"
    receipt = json.loads((data.parent / "manifest.json").read_text())
    hashes = {reference: REFERENCE_SHA256, data: receipt["output_sha256"][data.name]}
    for path, expected in hashes.items():
        if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
            raise ValueError(f"Unexpected variance input: {path.name}")
    with np.load(data, allow_pickle=False) as bundle:
        arrays = dict(bundle)
    keys = ["target_a", "target_b"]
    archived = pd.read_csv(reference).sort_values(keys)
    targets = pd.Index(arrays["targets"])
    parents = [targets.get_indexer(arrays[key]) for key in keys]
    if (tuple(arrays["panels"]) != PRIMARY_PROGRAMS or len(targets) != 105 or not targets.is_unique
            or np.min(parents) < 0 or arrays["single_draws"].shape != (300, 105, 4)
            or arrays["double_draws"].shape != (300, 104, 4)):
        raise ValueError("Expected 300 matched draws of 105 singles, 104 pairs and four signed programs.")
    for key in ("singles", "doubles", "single_draws", "double_draws"):
        if not np.isfinite(arrays[key]).all():
            raise ValueError(f"Non-finite scores in {key}.")
    for j, panel in enumerate(PRIMARY_PROGRAMS):
        ref = archived.loc[archived.panel_id.eq(panel)]
        for col, key in (("target_a", "target_a"), ("target_b", "target_b"),
                         ("development_fold", "folds"), ("n_cells", "double_n")):
            if not np.array_equal(ref[col], arrays[key]):
                raise ValueError(f"Frozen {col} mismatch in {panel}.")
        original = ref[["single_a_score", "single_b_score", "observed_shift"]].to_numpy()
        measured = np.column_stack([arrays["singles"][p, j] for p in parents] + [arrays["doubles"][:, j]])
        if not np.allclose(original, measured, atol=1e-12, rtol=0):
            raise ValueError(f"Original scores differ for {panel}.")
    return arrays, archived, {path.relative_to(results).as_posix(): value for path, value in hashes.items()}
