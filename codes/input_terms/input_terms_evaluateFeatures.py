"""Compare parent-response feature sets on the frozen Norman development pairs."""
import argparse
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import pandas as pd

from .ablation_folds import ablation_folds
from .ablation_metrics import ablation_metrics
from .check_reference import check_reference
from .panel_measurements import panel_measurements


FREEZE_SHA256 = "9e1b315d1b73e1f11b348a94adb8dd320ea053b45679f69157510871ed67e3e7"
FREEZE_COMMIT = "0814989ced07503bea6ab84d6dbe05f9c6ae0a23"


def main():
    """Verify the panel freeze, measure the allowed RNA rows and compare held-fold losses."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--norman-h5ad", type=Path)
    parser.add_argument("--output-dir", type=Path)
    args = parser.parse_args()
    root = args.root
    source = args.norman_h5ad or root / "data/h5ad/norman_2019_raw.h5ad"
    frozen = root / "results/shared_panel_freeze"
    freeze_bytes = (frozen / "manifest.json").read_bytes()
    if hashlib.sha256(freeze_bytes).hexdigest() != FREEZE_SHA256:
        raise ValueError("The biological freeze differs from the pre-fit release.")
    manifest = json.loads(freeze_bytes)
    for name in ["endpoints.csv", "markers.csv"]:
        if hashlib.sha256((frozen / name).read_bytes()).hexdigest() != manifest["output_sha256"][name]:
            raise ValueError(f"The frozen panel input {name} has changed.")
    endpoints, markers = [pd.read_csv(frozen / name, keep_default_na=False) for name in ["endpoints.csv", "markers.csv"]]
    print("Measuring frozen Norman endpoints in whitelisted cells.", flush=True)
    measurements, singles, selection = panel_measurements(root, source, endpoints, markers)
    print("Fitting four residual feature sets using the five frozen development folds.", flush=True)
    predictions, fits = ablation_folds(measurements)
    tables = ablation_metrics(predictions)
    checks = check_reference(root, markers, predictions, singles)
    tables.update({"measurements.csv": measurements, "single-scores.csv": singles.rename_axis("target").reset_index(),
                   "oof-predictions.csv": predictions, "fold-fits.csv": fits})
    output = args.output_dir or root / "results/program_ablation"
    output.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output) as tmp:
        stage = Path(tmp)
        for name, value in tables.items():
            value.to_csv(stage / name, index=False, float_format="%.15g")
        hashes = {name: hashlib.sha256((stage / name).read_bytes()).hexdigest() for name in tables}
        receipt = {
            "panel_manifest_sha256": FREEZE_SHA256, "prefit_git_commit": FREEZE_COMMIT,
            "pair_manifest_sha256": hashlib.sha256((root / "results/pair_split/manifest.json").read_bytes()).hexdigest(),
            "panel_file_sha256": {n: manifest["output_sha256"][n] for n in ["markers.csv", "endpoints.csv"]},
            "rna_source": source.name, "selected_rna": selection,
            "cell_counts": {role: item["n_cells"] for role, item in selection["selected_cells"].items()},
            "development_pairs": int(measurements.pair_id.nunique()),
            "development_target_singles": len(singles), "pairs_by_fold": measurements.groupby("development_fold").pair_id.nunique().to_dict(),
            "endpoints_by_role": measurements.groupby("role").program_id.nunique().to_dict(),
            "measurement": "Equal-weight marker log2 CPM shift, 0.05 CPM pseudocount and library-weighted lane references; singles use S, development doubles D.",
            "scale": "Per-program max(0.05, RMS of 105 single-target shifts). Parent and observed scores in measurements and OOF predictions use these scale units.",
            "regression": "One per program and training fold. Regress observed-minus-addition on train-fold z-scores (ddof 0); unpenalized intercept, mean squared loss plus 0.1 times sum of squared slopes.",
            "assessment": "Raw addition and four fixed feature models. For each role separately, mean standardized absolute error over programs within pair and then over all pairs.",
            "interval": "Fixed OOF losses; 10,000 paired pair bootstrap draws, percentile 95%, seed 4480. No panel resampling, tuning, refits or multiplicity correction. Shared parents may induce dependence.",
            "parent_sensitivity": "Omit every pair incident on one parent and compare fixed OOF losses. These influence summaries use predictions from the same original fits.",
            "reference_checks": checks, "output_sha256": hashes}
        (stage / "manifest.json").write_text(json.dumps(receipt, indent=2) + "\n")
        for name in [*tables, "manifest.json"]:
            (stage / name).replace(output / name)
    print(f"Wrote development feature ablation to {output}")


if __name__ == "__main__":
    main()
