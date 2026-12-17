from hashlib import sha256
import json

import numpy as np
import pandas as pd

from ..addition_scales.persistent_events import COMPARISONS


MODELS = COMPARISONS["strict"]
KEYS = ["program_id", "pair_id", "development_fold"]
RESIDUALS = [name + "_residual" for name in MODELS]
CUTOFFS = [name + "_cutoff" for name in MODELS]


def review_inputs(root, half_dir):
    """Verify the frozen records, reconstruct the nominations, and align every split to those same 104 pairs."""
    source = root / "results/addition_scales"
    manifest = source / "evaluation-manifest.json"
    digest = sha256(manifest.read_bytes()).hexdigest()
    if digest != "e1291551c639be21c0d668b780b597a5068a9a533be57e3eef2551d2ccd55aad":
        raise ValueError("The scale-persistence release has changed.")
    frozen = json.loads(manifest.read_bytes())
    half_receipt = half_dir / "half-manifest.json"
    half_digest = sha256(half_receipt.read_bytes()).hexdigest()
    half_name = "half-residuals.csv.gz"
    checks = {source / name: frozen["output_sha256"][name] for name in
              ["primary-persistent.csv", "event-cutoffs.csv", "event-labels.csv"]}
    checks[half_dir / half_name] = json.loads(half_receipt.read_bytes())["output_sha256"][half_name]
    for path, expected in checks.items():
        if sha256(path.read_bytes()).hexdigest() != expected:
            raise ValueError(f"Changed analysis input: {path.name}")
    full = pd.read_csv(source / "event-labels.csv", float_precision="round_trip").query("role == 'primary'")
    candidates = pd.read_csv(source / "primary-persistent.csv", float_precision="round_trip")
    programs = full[["program_id", "endpoint_label"]].drop_duplicates()
    pairs = full[["pair_id", "development_fold"]].drop_duplicates()
    if (len(programs) != 32 or not programs.program_id.is_unique or len(pairs) != 104 or not pairs.pair_id.is_unique
            or full.duplicated(KEYS).any() or len(full) != 32 * 104):
        raise ValueError("Expected the frozen complete 32-program by 104-pair design.")
    folded = ["program_id", "development_fold"]
    cutoffs = pd.read_csv(source / "event-cutoffs.csv", float_precision="round_trip").query(
        "program_id in @programs.program_id")[[*folded, *CUTOFFS]]
    full = full.drop(columns=CUTOFFS).merge(cutoffs, on=folded, validate="many_to_one")
    if len(full) != 32 * 104 or not full[CUTOFFS].gt(0).all().all():
        raise ValueError("Every full-cell observation requires four positive frozen cutoffs.")
    evidence = full[RESIDUALS].to_numpy()
    cut = full[CUTOFFS].to_numpy()
    directions = np.select([(evidence > cut).all(axis=1), (evidence < -cut).all(axis=1)],
                           ["above", "below"], default="ordinary")
    nominations = full[KEYS].assign(direction=directions).query("direction != 'ordinary'")
    pd.testing.assert_frame_equal(nominations.sort_values(KEYS).reset_index(drop=True),
                                  candidates[[*KEYS, "direction"]].sort_values(KEYS).reset_index(drop=True))
    if candidates.direction.value_counts().to_dict() != {"above": 115, "below": 77}:
        raise ValueError("Expected 192 primary scale-persistent nominations.")
    halves = pd.read_csv(half_dir / half_name, float_precision="round_trip")
    desired_seeds = list(range(4480, 4490))
    if (not np.isfinite(halves[RESIDUALS]).all().all() or set(halves.seed.unique()) != set(desired_seeds)
            or set(halves.half.unique()) != {"A", "B"} or halves.duplicated(["seed", "half", *KEYS]).any()
            or len(halves) != 20 * len(full)):
        raise ValueError("Expected a finite and unique measurement for every pair-program in all 20 halves.")
    valid = halves.merge(full[KEYS], on=KEYS, how="left", validate="many_to_one", indicator=True)
    if not valid._merge.eq("both").all():
        raise ValueError("Unexpected pair, fold or program in half measurements.")
    inputs = {"scale_evaluation_manifest_sha256": digest, "half_measurement_manifest_sha256": half_digest}
    return halves, cutoffs, programs, candidates, inputs
