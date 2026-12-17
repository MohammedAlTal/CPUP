"""Evaluate held-out Norman tree predictions against the frozen calibrated sum and large-event definition."""
import argparse
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

from .label_large_events import MODELS, label_large_events
from .model_errors import model_errors
from .signed_event_metrics import signed_event_metrics


def main():
    """Verify both releases, score the held folds, and publish error and event-recovery tables."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--results-dir", type=Path, help="Directory containing fit-manifest.json and out-of-fold predictions")
    args = parser.parse_args()
    results = args.results_dir or args.root / "results/program_nonlinear"
    previous = args.root / "results/program_errors/robustness"
    archive = (previous / "manifest.json").read_bytes()
    if hashlib.sha256(archive).hexdigest() != "57b0ac2cbcfe62c4e8fb810fe9a63a1014c723a002d83a3db8bacf7213833df3":
        raise ValueError("Unexpected release of the program-level large-departure thresholds.")
    fit_receipt = (results / "fit-manifest.json").read_bytes()
    inputs = {results / "oof-predictions.csv": json.loads(fit_receipt)["output_sha256"]["oof-predictions.csv"]}
    for name in ["thresholds.csv", "signed-event-recovery.csv", "half-scores.csv"]:
        inputs[previous / name] = json.loads(archive)["output_sha256"][name]
    for path, digest in inputs.items():
        if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError(f"Changed evaluation input: {path.name}")
    rows = pd.read_csv(results / "oof-predictions.csv", float_precision="round_trip")
    if (len(rows) != 104 * 39 or rows.duplicated(["pair_id", "program_id"]).any()
            or rows.groupby("role").program_id.nunique().to_dict() != {"primary": 32, "sensitivity": 7}
            or rows.groupby("program_id").pair_id.nunique().ne(104).any()
            or rows.pair_id.nunique() != 104 or rows.groupby("pair_id").development_fold.nunique().ne(1).any()
            or set(rows.development_fold) != {1, 2, 3, 4, 5}
            or not np.isfinite(rows[["observed", *MODELS]]).all().all()):
        raise ValueError("Expected finite forecasts for all 104 development pairs, 39 programs and five original folds.")
    thresholds = pd.read_csv(previous / "thresholds.csv")
    labels = label_large_events(rows, thresholds)
    archive_cols = ["program_id", "pair_id", "departure_full", "correction_full", "large_cutoff"]
    old = pd.read_csv(previous / "half-scores.csv", usecols=archive_cols).set_index(archive_cols[:2], verify_integrity=True)
    current = labels.set_index(archive_cols[:2]).sort_index()
    pd.testing.assert_index_equal(current.index, old.sort_index().index)
    old = old.loc[current.index]
    for name, departure in [("observed", old.departure_full), ("calibrated", old.correction_full)]:
        prior_direction = np.select([departure > old.large_cutoff, departure < -old.large_cutoff],
                                    ["above", "below"], default="ordinary")
        np.testing.assert_array_equal(current[name + "_direction"], prior_direction)

    metrics = model_errors(rows, labels)
    events, overlap = signed_event_metrics(labels)
    counts = ["n_pair_programs", "n_observed", "n_predicted", "true_positives"]
    previous_events = pd.read_csv(previous / "signed-event-recovery.csv").rename(
        columns={"hits": "true_positives", "event_direction": "direction"}).set_index(["role", "direction"])
    new_events = events.query("model == 'calibrated'").set_index(["role", "direction"])
    pd.testing.assert_frame_equal(new_events[counts].sort_index(), previous_events[counts].sort_index())
    metrics.update({"signed-events.csv": events, "event-overlap.csv": overlap, "event-labels.csv": labels})
    with TemporaryDirectory(dir=results) as tmp:
        stage = Path(tmp)
        for name, frame in metrics.items():
            frame.to_csv(stage / name, index=False, float_format="%.15g")
        receipt = {
            "fit_manifest_sha256": hashlib.sha256(fit_receipt).hexdigest(),
            "archived_event_manifest_sha256": hashlib.sha256(archive).hexdigest(),
            "input_sha256": {path.name: digest for path, digest in inputs.items()},
            "event_rule": "Each program's 90th percentile of absolute observed-minus-additive residuals in the other four folds, strict exceedance; require matching signs for recovery.",
            "validation": "All 195 fold/program cutoffs reproduced within 1e-10 relative and absolute tolerance. All 4056 observed and calibrated event labels matched their archived classifications.",
            "mae": "Mean absolute scaled error over programs within pair, then mean over pairs. Primary and sensitivity programs are scored separately.",
            "interval": "10,000 whole-pair bootstrap draws with seed 4480. Fixed out-of-fold losses. Delta is candidate MAE minus reference MAE. Shared parents and overlapping training folds can induce dependence.",
            "events": "Count pair-program events for each direction separately. Precision is undefined when no events are called. Raw addition has zero calls by construction.",
            "output_sha256": {name: hashlib.sha256((stage / name).read_bytes()).hexdigest() for name in metrics}}
        (stage / "evaluation-manifest.json").write_text(json.dumps(receipt, indent=2) + "\n")
        for name in [*metrics, "evaluation-manifest.json"]:
            (stage / name).replace(results / name)
    print(f"Scored {len(rows):,} development pair–program responses in {results}")


if __name__ == "__main__":
    main()
