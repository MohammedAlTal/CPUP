"""Compare the two additive nulls and identify their shared signed departures in Norman development pairs."""
import argparse
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

from .persistent_events import persistent_events
from .scale_departures import scale_departures
from .scale_error_tables import scale_error_tables


def main():
    """Verify released program forecasts, compare errors, and publish the complete signed-event tables."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--results-dir", type=Path, help="Folder containing marker-derived program forecasts")
    args = parser.parse_args()
    results = args.results_dir or args.root / "results/addition_scales"
    path = results / "program-forecasts.csv"
    receipt = json.loads((results / "measurement-manifest.json").read_bytes())
    inputs = {path: receipt["output_sha256"][path.name],
              args.root / "results/program_errors/robustness/thresholds.csv":
                  "8cc7af3930914f149f80c5a8a5d6035c56713e621bd8850f889f601396c75805",
              args.root / "results/program_nonlinear/event-labels.csv":
                  "e942e0e1ddbebe16da87801011858d53330866b77a79a1dd18f36fe2239701f7"}
    for filename, expected in inputs.items():
        if hashlib.sha256(filename.read_bytes()).hexdigest() != expected:
            raise ValueError(f"Unexpected input: {filename.name}")
    forecasts = pd.read_csv(path, float_precision="round_trip")
    cohort = forecasts[["pair_id", "development_fold"]].drop_duplicates()
    markers = forecasts[["program_id", "role"]].drop_duplicates()
    if (not cohort.pair_id.is_unique or cohort.development_fold.value_counts().to_dict() != {1:21,2:21,3:21,4:21,5:20}
            or not markers.program_id.is_unique or markers.role.value_counts().to_dict() != {"primary":32,"sensitivity":7}
            or len(forecasts) != len(cohort) * len(markers) or not forecasts[["log_scale", "cpm_scale"]].gt(0).all().all()):
        raise ValueError("The cohort must match the 104 frozen pairs, five folds and 39 measurable programs.")
    summaries = scale_error_tables(forecasts)
    labels, cutoffs = scale_departures(forecasts)
    old_path = args.root / "results/program_nonlinear/event-labels.csv"
    keys = ["pair_id", "program_id", "development_fold"]
    old_labels = pd.read_csv(old_path, usecols=[*keys, "observed_direction"]).set_index(keys, verify_integrity=True)
    current = labels.set_index(keys, verify_integrity=True).sort_index()
    pd.testing.assert_index_equal(current.index, old_labels.sort_index().index)
    np.testing.assert_array_equal(current.archived_log_direction, old_labels.loc[current.index, "observed_direction"])
    threshold_keys = ["program_id", "development_fold"]
    earlier = pd.read_csv(args.root / "results/program_errors/robustness/thresholds.csv").rename(
        columns={"held_fold": "development_fold"}).set_index(threshold_keys, verify_integrity=True).sort_index()
    actual = cutoffs.set_index(threshold_keys, verify_integrity=True).sort_index()
    pd.testing.assert_index_equal(actual.index, earlier.index)
    np.testing.assert_allclose(actual.archived_log_cutoff, earlier.large_departure_cutoff, atol=1e-9, rtol=1e-9)
    np.testing.assert_array_equal(actual.n_train_pairs, earlier.n_training_pairs)
    overlap, events = persistent_events(labels)
    core_fields = ["direction", "rank", "pair_id", "program_id", "endpoint_label", "min_cutoff_ratio",
                   "development_fold", "any_clipped", "negative_log_markers", "negative_linear_markers",
                   "observed_log", "log_null_log", "linear_null_log", "observed_cpm", "log_null_cpm", "linear_null_cpm"]
    primary_events = events.loc[events.role.eq("primary") & events.comparison.eq("strict"), core_fields]
    summaries.update({"event-labels.csv": labels, "event-cutoffs.csv": cutoffs, "event-overlap.csv": overlap,
                      "persistent-departures.csv": events, "primary-persistent.csv": primary_events})
    with TemporaryDirectory(dir=results) as work:
        stage = Path(work)
        for name, table in summaries.items():
            table.to_csv(stage / name, index=False, float_format="%.15g")
        manifest = {"measurement_manifest_sha256": hashlib.sha256((results/"measurement-manifest.json").read_bytes()).hexdigest(),
                    "input_sha256": {filename.name: digest for filename, digest in inputs.items()},
                    "cohort": "104 Norman development pairs; 32 primary and 7 sensitivity programs scored separately.",
                    "score": "Mean absolute scaled error over available programs within pair and then over pairs; delta is linear minus log.",
                    "uncertainty": "Fixed forecasts; 10000 whole-pair bootstrap draws, percentile interval, seed 4480.",
                    "event_cutoff": "Training-fold 90th percentile of absolute residuals for each program, forecast and readout. Strict exceedance in the same signed direction.",
                    "verification": "All 195 archived log cutoffs and 4056 archived log event directions reproduced.",
                    "n_archived_vs_physical_log_directions_changed": int((labels.archived_log_direction != labels.log_on_log_direction).sum()),
                    "output_sha256": {name: hashlib.sha256((stage/name).read_bytes()).hexdigest() for name in summaries}}
        (stage / "evaluation-manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
        for name in [*summaries, "evaluation-manifest.json"]:
            (stage / name).replace(results / name)
    print(f"Scored {len(forecasts):,} Norman development pair-program measurements.")


if __name__ == "__main__":
    main()
