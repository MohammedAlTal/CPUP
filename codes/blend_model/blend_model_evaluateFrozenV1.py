import fcntl
import hashlib
import json
import os
from datetime import datetime, timezone
from pathlib import Path
from tempfile import TemporaryDirectory

import pandas as pd

from .measure_locked_doubles import measure_locked_doubles
from .v1_release_files import v1_release_files
from .verified_v1_freeze import verified_v1_freeze
from .write_v1_comparison import write_v1_comparison


def evaluate_frozen_v1(project_dir: Path, data_dir: Path) -> Path:
    """Read test RNA once for a verified freeze, archive the labels, then evaluate all frozen forecasts together."""
    root = Path(project_dir)
    results = root / "results"
    freeze_dir = results / "v1_freeze"
    measured = results / "v1_test_measurements"
    output = results / "v1_test"
    opening = results / "v1_unblinding.json"
    fd = os.open(results, os.O_RDONLY)
    try:
        fcntl.flock(fd, fcntl.LOCK_EX)
        freeze = verified_v1_freeze(freeze_dir)
        freeze_hash = freeze["freeze_sha256"]
        if output.exists() and not measured.exists():
            raise ValueError("Archived test measurements are missing. Restore the saved release.")
        if not measured.exists():
            for name, digest in freeze["source_sha256"].items():
                if hashlib.sha256((Path(__file__).parent / name).read_bytes()).hexdigest() != digest:
                    raise ValueError(f"Restore the frozen measurement and analysis code before unblinding: {name}")
            with opening.open("x", encoding="utf-8") as stream:
                json.dump({"freeze_sha256": freeze_hash, "opened_utc": datetime.now(timezone.utc).isoformat()},
                          stream, indent=2)
                stream.write("\n")
            tables, provenance = measure_locked_doubles(
                data_dir, results / "pair_split", root / "data/program-panels/k562-review-v1/panels.json", freeze_dir,
            )
            with TemporaryDirectory(dir=results) as temp:
                stage = Path(temp) / measured.name
                stage.mkdir()
                for name, table in tables.items():
                    table.to_csv(stage / (name.replace("_", "-") + ".csv"), index=False, float_format="%.17g")
                meta = {"freeze_sha256": freeze_hash, "measurement": provenance, "sha256": v1_release_files(stage)}
                (stage / "manifest.json").write_text(json.dumps(meta, indent=2) + "\n")
                stage.rename(measured)
        record = json.loads(opening.read_bytes())
        meta = json.loads((measured / "manifest.json").read_bytes())
        if (record["freeze_sha256"] != freeze_hash or meta["freeze_sha256"] != freeze_hash
                or meta["sha256"] != v1_release_files(measured)):
            raise ValueError("Test measurements differ from the archived opening for this model freeze.")
        measurement_hash = hashlib.sha256((measured / "manifest.json").read_bytes()).hexdigest()
        if output.exists():
            meta = json.loads((output / "manifest.json").read_bytes())
            if (meta["freeze_sha256"] != freeze_hash or meta["measurement_sha256"] != measurement_hash
                    or meta["sha256"] != v1_release_files(output)):
                raise ValueError("Restore the archived test evaluation matching this model freeze.")
            return output
        forecasts = pd.read_csv(freeze_dir / "locked-predictions.csv")
        labels = pd.read_csv(measured / "test-labels.csv")
        with TemporaryDirectory(dir=results) as temp:
            stage = Path(temp) / output.name
            write_v1_comparison(forecasts, labels, stage, "Locked test")
            scored = forecasts.merge(labels, on=["target_a", "target_b", "panel_id"], validate="one_to_one")
            scored.to_csv(stage / "predictions-and-outcomes.csv", index=False, float_format="%.17g")
            meta = {"version": "norman-ensemble-test-v1", "freeze_sha256": freeze_hash,
                    "measurement_sha256": measurement_hash, **record, "completed_utc": datetime.now(timezone.utc).isoformat(),
                    "pairs": 27, "programs": 4, "model_count": 8, "bootstrap_seed": 4482, "bootstrap_draws": 2000,
                    "sha256": v1_release_files(stage)}
            (stage / "manifest.json").write_text(json.dumps(meta, indent=2) + "\n")
            stage.rename(output)
        return output
    finally:
        os.close(fd)
