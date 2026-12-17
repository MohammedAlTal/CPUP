import fcntl
import hashlib
import json
import os
import platform
from datetime import datetime, timezone
from importlib.metadata import version
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

from .fit_v1_ensemble import fit_v1_ensemble
from .v1_release_files import FROZEN_INPUTS, MODELS, v1_release_files
from .verified_v1_freeze import verified_v1_freeze
from .write_v1_comparison import write_v1_comparison


def freeze_v1_ensemble(project_dir: Path) -> Path:
    """Fit from development inputs, score out-of-fold forecasts and freeze the forecasts for the 27 test pairs."""
    root = Path(project_dir)
    results = root / "results"
    freeze_dir = results / "v1_freeze"
    fd = os.open(results, os.O_RDONLY)
    try:
        fcntl.flock(fd, fcntl.LOCK_EX)
        if freeze_dir.exists():
            verified_v1_freeze(freeze_dir)
            return freeze_dir
        if any((results / name).exists() for name in ("v1_test", "v1_test_measurements", "v1_freeze.sha256")):
            raise ValueError("A prior freeze receipt or test release exists. Restore the original model freeze.")
        for relative, expected in FROZEN_INPUTS.items():
            if hashlib.sha256((root / relative).read_bytes()).hexdigest() != expected:
                raise ValueError(f"Frozen fitting input differs: {relative}")
        baseline = results / "development_addition"
        locked_parents = pd.read_csv(baseline / "locked-test-addition.csv")
        tables = fit_v1_ensemble(
            pd.read_csv(baseline / "development-addition.csv"),
            pd.read_csv(results / "pair_split/pairs.csv"),
            pd.read_csv(baseline / "single-score-scales.csv"),
            pd.read_csv(results / "single_responses/half-scores.csv"), locked_parents,
        )
        keys = ["target_a", "target_b", "panel_id"]
        locked = tables["locked_predictions"].set_index(keys).sort_index()
        reference = locked_parents.set_index(keys).sort_index()
        if (not locked.index.equals(reference.index)
                or not np.allclose(locked["addition"], reference["additive_score"], atol=1e-12, rtol=0)):
            raise ValueError("Locked pair identities or additive forecasts differ from the sealed baseline.")
        with TemporaryDirectory(dir=results) as temp:
            stage = Path(temp) / "v1_freeze"
            stage.mkdir()
            (stage / "amendment.md").write_bytes((root / "mkd/evaluation/v1-amendment.md").read_bytes())
            for name, filename in [("development_predictions", "development-predictions.csv"),
                                   ("locked_predictions", "locked-predictions.csv"),
                                   ("weights", "weights.csv"), ("ridge_fits", "ridge-fits.csv")]:
                tables[name].to_csv(stage / filename, index=False, float_format="%.17g")
            development = tables["development_predictions"]
            labels = development[[*keys, "development_fold", "observed_shift", "n_cells"]]
            write_v1_comparison(development.drop(columns=["observed_shift", "n_cells"]), labels,
                                stage / "development", "Out-of-fold development")
            manifest = {
                "version": "norman-ensemble-v1", "state": "frozen-before-test",
                "frozen_utc": datetime.now(timezone.utc).isoformat(), "models": list(MODELS),
                "development_pairs": 104, "locked_pairs": 27, "primary_programs": 4,
                "development_design": "Nested cross-fitting with immutable outer folds 1 to 5.",
                "final_fit": "All development pairs; weight-training corrections from the five held-out folds.",
                "loss": "Standardized squared training loss; primary evaluation uses equal-pair standardized MAE.",
                "ridge_penalty": 0.1, "pooling_multiplier": 10, "repeatability_coefficient": 0.25,
                "split_half_seeds": list(range(4500, 4510)),
                "inputs": FROZEN_INPUTS, "sha256": v1_release_files(stage),
                "source_sha256": {p.name: hashlib.sha256(p.read_bytes()).hexdigest()
                                  for p in sorted(Path(__file__).parent.glob("*.py"))},
                "python": platform.python_version(), "packages": {k: version(k) for k in ("numpy", "pandas", "matplotlib")},
            }
            manifest_bytes = (json.dumps(manifest, indent=2) + "\n").encode()
            (stage / "manifest.json").write_bytes(manifest_bytes)
            stage_receipt = stage.with_suffix(".sha256")
            stage_receipt.write_text(hashlib.sha256(manifest_bytes).hexdigest() + "\n")
            verified_v1_freeze(stage)
            stage_receipt.rename(freeze_dir.with_suffix(".sha256"))
            stage.rename(freeze_dir)
        return freeze_dir
    finally:
        os.close(fd)
