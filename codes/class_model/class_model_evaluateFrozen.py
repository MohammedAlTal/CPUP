import argparse
import fcntl
from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd


def evaluate_frozen(truth_path, model_dir, expected_digest):
    """Join one historical release to the already-frozen forecasts, verifying hashes before reading outcomes."""
    freeze_path = model_dir / "norman-fit-receipt.json"
    release_path = model_dir / "norman-historical-evaluation.json"
    with freeze_path.open("rb") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        frozen_bytes = lock.read()
        if sha256(frozen_bytes).hexdigest() != expected_digest:
            raise ValueError("The reviewed pre-outcome fit receipt does not match.")
        freeze = json.loads(frozen_bytes)
        files = {task: model_dir / f"norman-frozen-{task}.csv.gz" for task in ("common", "own")}
        for path in files.values():
            if sha256(path.read_bytes()).hexdigest() != freeze["output_sha256"][path.name]:
                raise ValueError(f"Frozen predictions changed: {path.name}.")
        if release_path.exists():
            record = json.loads(release_path.read_text())
            if (record["fit_receipt_sha256"] != expected_digest or
                    any(sha256((model_dir / name).read_bytes()).hexdigest() != digest
                        for name, digest in record["output_sha256"].items())):
                raise ValueError("Historical evaluation receipt changed.")
            print("The recorded historical evaluation was verified without reopening outcomes.")
            return
        with np.load(truth_path, allow_pickle=False) as source:
            raw = dict(source)
        pair_index = pd.MultiIndex.from_arrays([raw["target_a"],raw["target_b"]], names=["target_a","target_b"])
        if not pair_index.is_unique or len(pair_index) != 27:
            raise ValueError("Expected 27 distinct historical combinations.")
        record = {"fit_receipt_sha256": expected_digest, "outcome_sha256": sha256(truth_path.read_bytes()).hexdigest(),
                  "pairs": 27, "output_sha256": {}}
        keys = ["target_a","target_b","panel_id"]
        with TemporaryDirectory(dir=model_dir) as staging:
            stage = Path(staging)
            for task, kind in [("common","anchor"),("own","panel")]:
                preds = pd.read_csv(files[task],float_precision="round_trip")
                ids = pd.Index(raw[kind+"_ids"],name="panel_id")
                scores = raw["test_"+kind]
                if (not ids.is_unique or scores.shape != (27,len(ids)) or not np.isfinite(scores).all()
                        or not preds.development_fold.eq(0).all() or "observed" in preds
                        or preds.duplicated([*keys,"family"]).any()
                        or set(ids) != set(preds.panel_id)
                        or not pd.MultiIndex.from_frame(preds[keys[:2]].drop_duplicates()).sort_values().equals(
                            pair_index.sort_values())):
                    raise ValueError(f"Historical {task} keys or measurements changed.")
                matrix = pd.DataFrame(scores, index=pair_index, columns=ids)
                observations = matrix.stack().rename("observed").reset_index()
                merged = preds.merge(observations, on=keys, how="left", validate="many_to_one")
                if len(observations) != len(merged[keys].drop_duplicates()) or merged.observed.isna().any():
                    raise ValueError("Frozen historical forecasts did not all match observations.")
                path = stage / f"norman-historical-{task}.csv.gz"
                merged.to_csv(path,index=False,float_format="%.12g",compression={"method":"gzip","mtime":0})
                record["output_sha256"][path.name] = sha256(path.read_bytes()).hexdigest()
            (stage / release_path.name).write_text(json.dumps(record,indent=2)+"\n")
            for name in [*record["output_sha256"], release_path.name]:
                (stage / name).replace(model_dir / name)
        print("Evaluated the frozen models on 27 historical Norman combinations.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=evaluate_frozen.__doc__)
    parser.add_argument("--truth",type=Path,default=Path("results/family_historical/norman-historical.npz"))
    parser.add_argument("--model-dir",type=Path,default=Path("results/family_models"))
    parser.add_argument("--receipt-sha256",required=True)
    args = parser.parse_args()
    evaluate_frozen(args.truth,args.model_dir,args.receipt_sha256)
