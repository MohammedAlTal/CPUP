from hashlib import sha256

import numpy as np
import pandas as pd


INPUT_HASHES = {
    "measurements.csv": "2564cfd0be63d95ddc89756501d590ae20a7d6c1a690e20a8edcacc27aac52c0",
    "oof-predictions.csv": "a28a6bd7054c71c523633befb953f874c37522e6a3b86e52bf24bf88f0dfd224",
}


def development_inputs(root):
    """Check the pinned Norman measurements against the archived calibrated-sum comparison."""
    source = root / "results/program_ablation"
    for name, expected in INPUT_HASHES.items():
        if sha256((source / name).read_bytes()).hexdigest() != expected:
            raise ValueError(f"Changed Norman development input: {name}")
    keys = ["pair_id", "program_id"]
    rows = pd.read_csv(source / "measurements.csv", float_precision="round_trip")
    rows = rows.set_index(keys, verify_integrity=True).sort_index()
    archive = pd.read_csv(source / "oof-predictions.csv", float_precision="round_trip")
    calibrated = archive.loc[archive.model.eq("sum")].set_index(keys, verify_integrity=True).sort_index()
    pd.testing.assert_frame_equal(rows, calibrated[rows.columns])
    ids = rows.reset_index()
    pairs = ids[["pair_id", "target_a", "target_b", "development_fold"]].drop_duplicates()
    programs = ids[["program_id", "role"]].drop_duplicates()
    sizes = pairs.groupby("development_fold").size().to_dict()
    if (not pairs.pair_id.is_unique or sizes != {1: 21, 2: 21, 3: 21, 4: 21, 5: 20}
            or not programs.program_id.is_unique or programs.role.value_counts().to_dict() != {"primary": 32, "sensitivity": 7}
            or len(rows) != len(pairs) * len(programs)):
        raise ValueError("Incomplete frozen development pair-by-program design.")
    if not np.isfinite(ids[["parent_a", "parent_b", "observed", "scale"]].to_numpy()).all() or ids.scale.le(0).any():
        raise ValueError("Invalid RNA measure or program scale.")
    return ids, calibrated.predicted
