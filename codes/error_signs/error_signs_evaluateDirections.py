"""Trace the calibrated sum's held-fold errors by parent directions and departures from addition."""

import argparse
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from .development_forecasts import INPUT_HASHES, development_forecasts
from .direction_summaries import direction_summaries
from .label_program_errors import DEPARTURE_TOLERANCE, label_program_errors
from .pair_strata import pair_strata


def main():
    """Verify the released cohort, stratify its errors and save pair-level uncertainty and checksums."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--output-dir", type=Path)
    args = parser.parse_args()
    detail = label_program_errors(development_forecasts(args.root))
    grouped = pair_strata(detail)
    summary, contrasts, omissions = direction_summaries(grouped)
    tables = {"pair-program-errors.csv": detail, "error-strata.csv": summary,
              "direction-contrasts.csv": contrasts, "parent-omission.csv": omissions}
    output = args.output_dir or args.root / "results/program_errors"
    output.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output) as tmp:
        stage = Path(tmp)
        for name, frame in tables.items():
            frame.to_csv(stage / name, index=False, float_format="%.15g")
        receipt = {
            "archive_commit": "c4dd70cca10e743d511820b36278578d843e08ab",
            "input_sha256": INPUT_HASHES,
            "pairs": detail.pair_id.nunique(),
            "programs_by_role": detail.groupby("role").program_id.nunique().to_dict(),
            "parent_direction": "Signs of the scaled single responses. Either parent exactly zero gets a separate group.",
            "double_direction": "Observed signed shift minus the raw additive forecast for this pair and program.",
            "double_tie_absolute_tolerance_scaled_units": DEPARTURE_TOLERANCE,
            "signed_miss": "Observed shift minus out-of-fold calibrated prediction. Positive means underprediction.",
            "calibration_gain": "Raw additive absolute error minus calibrated absolute error, in program-scale units.",
            "weighting": "Average observations within each represented pair and stratum, then average pairs. Marginals and overall are recomputed from underlying observations. Roles remain separate.",
            "uncertainty": "10,000 common whole-pair bootstrap samples; seed 4480; percentile 95% intervals, fixed predictions. Each sample reweights only represented pairs within each stratum. Contrasts are differences between stratum means from the same draws. Parent-omission drops all evaluation pairs involving that parent without refitting.",
            "interpretation": "Observed departures define retrospective groups. Shared outcomes, parents and overlapping training folds limit interpretation. Above and below refer to signed expression change; an increase, synergy or antagonism cannot be assumed.",
            "output_sha256": {name: hashlib.sha256((stage / name).read_bytes()).hexdigest() for name in tables},
        }
        (stage / "direction-manifest.json").write_text(json.dumps(receipt, indent=2) + "\n")
        for name in [*tables, "direction-manifest.json"]:
            (stage / name).replace(output / name)
    print(f"Wrote error summaries for {detail.pair_id.nunique()} development pairs to {output}")


if __name__ == "__main__":
    main()
