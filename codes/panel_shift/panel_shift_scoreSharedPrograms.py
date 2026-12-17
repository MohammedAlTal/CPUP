"""Measure the 39 shared manual program definitions in the frozen single-target samples."""
import argparse
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import pandas as pd

from .review_inputs import review_inputs
from .join_panel_measurements import join_panel_measurements
from .plot_shared_repeatability import plot_shared_repeatability
from .score_shared_screen import score_shared_screen
from .shared_marker_weights import shared_marker_weights


def main():
    """Write candidate-gene S-control QC or produce reviewed target matrices and reproducibility receipts."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--h5ad-dir", type=Path, help="Directory containing the Norman and Wessels review H5ADs.")
    parser.add_argument("--wessels-archive", type=Path,
                        default=Path.home() / "Library/Caches/cdse/GSE213957_THP1-CaRPool-seq_and_GSE213957_HEX293FTstabRNA.tar.gz",
                        help="Local public GEO archive supplying the original human feature IDs.")
    parser.add_argument("--output-dir", type=Path)
    parser.add_argument("--control-qc-only", action="store_true")
    args = parser.parse_args()
    source = args.h5ad_dir or args.root / "data/h5ad"
    output = args.output_dir or args.root / "results/shared_programs"
    output.mkdir(parents=True, exist_ok=True)
    defs_path = args.root / "results/shared_program_definitions"
    definitions, control_qc, screens = review_inputs(args.root, source, args.wessels_archive)
    with TemporaryDirectory(dir=output) as directory:
        stage = Path(directory)
        qc_path = stage / "control-gene-qc.csv"
        control_qc.to_csv(qc_path, index=False, float_format="%.15g")
        if args.control_qc_only:
            qc_path.replace(output / qc_path.name)
            return
        freeze = json.loads((defs_path / "manifest.json").read_text())
        review_path = defs_path / "panel-review.csv"
        for path, expected in [(qc_path, freeze["input_sha256"]["control_qc"]),
                               (review_path, freeze["output_sha256"]["panel-review.csv"]),
                               (defs_path / "definitions.csv", freeze["input_sha256"]["definitions"])]:
            if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
                raise ValueError(f"{path.name} differs from the frozen eligibility manifest.")
        panels = pd.read_csv(review_path, keep_default_na=False)
        if not panels.program_id.equals(definitions.program_id):
            raise ValueError("Final panel IDs differ from the complete candidate dictionary.")
        receipt = {"quantity": "Equal-weight average of marker log2((condition CPM + .05)/(matched S CPM + .05)).",
                   "reference": "Full library CPM. S-control lane means weighted by the condition's lane library totals.",
                   "selection": "Only frozen S controls and supported single-target RNA rows. No double RNA rows indexed.",
                   "missing": "All 39 columns retained. Blank score = insufficient eligible shared markers.",
                   "input_requirements": ["norman_2019_raw.h5ad", "WesselsSatija2023.h5ad",
                                          args.wessels_archive.name + " (only GEXGDO1.features.tsv.gz used)"],
                   "panel_review_sha256": freeze["output_sha256"]["panel-review.csv"],
                   "seed_range": [4500, 4509], "dimensionality": {"candidate_panels": len(panels),
                   "scored_panels": int(panels.eligible_for_scoring.sum())}, "screens": {}}
        weights = shared_marker_weights(definitions, panels)
        weights.to_csv(stage / "marker-program-weights.csv", float_format="%.15g")
        combined = []
        for name, screen in screens.items():
            qc, evidence = score_shared_screen(args.root, name, screen, panels, stage)
            combined.append(qc)
            receipt["screens"][name] = evidence
        metrics = pd.concat(combined, ignore_index=True)
        metrics.to_csv(stage / "technical-review.csv", index=False, float_format="%.15g")
        table = join_panel_measurements(panels, metrics)
        table.to_csv(stage / "review-table.csv", index=False, float_format="%.15g")
        plot_shared_repeatability(table, stage)
        receipt["output_sha256"] = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(stage.iterdir())}
        (stage / "manifest.json").write_text(json.dumps(receipt, indent=2) + "\n")
        for filename in [*receipt["output_sha256"], "manifest.json"]:
            (stage / filename).replace(output / filename)
    print(f"Shared single-target measurements written to {output}")


if __name__ == "__main__":
    main()
