"""Check Norman development error strata using disjoint cells, small-parent and large-departure thresholds."""
import argparse
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import pandas as pd

from ..program_ablation.evaluate_features import FREEZE_SHA256
from .direction_sensitivity import direction_sensitivity
from .measure_disjoint_halves import measure_disjoint_halves
from .summarize_direction_sensitivity import summarize_direction_sensitivity


def main():
    """Verify the frozen fits, pool disjoint cells, and write retrospective error diagnostics."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--norman-h5ad", type=Path)
    parser.add_argument("--output-dir", type=Path)
    args = parser.parse_args()
    analysis = args.root / "results/program_ablation"
    registry = args.root / "results/shared_panel_freeze"
    source_manifest = (analysis / "manifest.json").read_bytes()
    receipt_hash = hashlib.sha256(source_manifest).hexdigest()
    if receipt_hash != "de3051b501bb725feff5c521e9e061ed61fa69155d936baca23f4370b320c4fc":
        raise ValueError("Unexpected development ablation release.")
    receipt = json.loads(source_manifest)
    if hashlib.sha256((registry / "manifest.json").read_bytes()).hexdigest() != FREEZE_SHA256:
        raise ValueError("Unexpected marker freeze.")
    inputs = {registry / "markers.csv": receipt["panel_file_sha256"]["markers.csv"]}
    for name in ["oof-predictions.csv", "fold-fits.csv"]:
        inputs[analysis / name] = receipt["output_sha256"][name]
    for path, digest in inputs.items():
        if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError(f"Unexpected data in {path.name}.")
    rows = pd.read_csv(analysis / "oof-predictions.csv").query("model == 'sum'")
    fits = pd.read_csv(analysis / "fold-fits.csv").query("model == 'sum'").set_index(["program_id", "held_fold"])
    source = args.norman_h5ad or args.root / "data/h5ad/norman_2019_raw.h5ad"
    seed = 4480
    singles, doubles, selection = measure_disjoint_halves(args.root, source, pd.read_csv(registry / "markers.csv"), seed)
    observations, cutoffs = direction_sensitivity(rows, fits, singles, doubles)
    summary, events = summarize_direction_sensitivity(observations)
    outputs = {"half-scores.csv": observations, "thresholds.csv": cutoffs, "strata-checks.csv": summary,
               "signed-event-recovery.csv": events}
    output = args.output_dir or args.root / "results/program_errors/robustness"
    output.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output) as temporary:
        stage = Path(temporary)
        for filename, data in outputs.items():
            data.to_csv(stage / filename, index=False, float_format="%.12g")
        manifest = {"ablation_manifest_sha256": receipt_hash,
                    "panel_manifest_sha256": FREEZE_SHA256, "partition_seed": seed, "partition": selection,
                    "partition_blocks": ["condition_role", "condition", "gemgroup"], "fits": "archived fold of each pair",
                    "full_score_check": "Recombined raw counts reproduce both parent shifts, observed shift and calibrated forecast for all 4056 rows within 1e-10.",
                    "output_sha256": {name: hashlib.sha256((stage / name).read_bytes()).hexdigest() for name in outputs}}
        (stage / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
        for filename in [*outputs, "manifest.json"]:
            (stage / filename).replace(output / filename)


if __name__ == "__main__":
    main()
