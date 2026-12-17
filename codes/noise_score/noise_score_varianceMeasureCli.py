import argparse
import gzip
import hashlib
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

from .ensemble_display import PRIMARY_PROGRAMS
from .v1_release_files import FROZEN_INPUTS
from .variance_measure_arrays import variance_measure_arrays
from .variance_measure_cells import variance_measure_cells


INPUT_SHA256 = {
    "results/pair_split/manifest.json": "b82d16f4f9b58cdd4860937d7f0203e8a085bb6fb6b8eb277aaca588f946ec0a",
    "results/pair_split/pairs.csv": FROZEN_INPUTS["results/pair_split/pairs.csv"],
    "results/single_responses/responses.csv": "2a1e52f5d9384940b0460f857e645a102fed7a87c3ed068f958fddd232eb0cee",
    "results/development_addition/development-labels.csv": "e8a986bb072a01fb7930b4f4243a5adb0e6e97cf254187e4bd846e1320e90eed",
    "data/program-panels/k562-review-v1/panels.json": "708cc4e0ca9a42891f8551cd4189fc377eb55e3998cd3d59060960ea27c4275c",
    "data/program-panels/k562-review-v1/single-and-control-counts.csv.gz":
        "d3d5cc9eb9a89d511f9b9d369dee87c8f0fd2d03e0aca8e5ab57566d436df19f",
}


def variance_measure_cli() -> None:
    """Verify the frozen cohort and generate 300 stratified cell bootstraps of each measured program."""
    cache = Path.home() / ("Library/Caches" if sys.platform == "darwin" else ".cache") / "cdse"
    parser = argparse.ArgumentParser(description="Resample Norman RNA measurements for the 104 development pairs.")
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--data-dir", type=Path, default=cache / "GSE133344")
    parser.add_argument("--output-dir", type=Path)
    parser.add_argument("--development-cells", type=Path, help="Verified compressed development extract from the notebook.")
    args = parser.parse_args()
    output = args.output_dir or args.root / "results/variance_measurements"
    paths = {}
    for name, digest in INPUT_SHA256.items():
        path = args.root / name
        if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError(f"Unexpected frozen measurement file: {path}")
        paths[path.name] = path
    frozen = json.loads(paths["manifest.json"].read_bytes())
    definition = json.loads(paths["panels.json"].read_bytes())["panels"]
    panels = {p["id"]: p["markers"] for p in definition if p["role"] == "primary"}
    if tuple(panels) != PRIMARY_PROGRAMS:
        raise ValueError("Unexpected order of the four primary endpoints.")
    markers = [marker for members in panels.values() for marker in members]
    singles = pd.read_csv(paths["single-and-control-counts.csv.gz"], keep_default_na=False)
    singles = singles.sort_values("barcode").reset_index(drop=True)
    pairs = pd.read_csv(paths["pairs.csv"]).query("split == 'development'").sort_values(["target_a", "target_b"])
    if args.development_cells is None:
        print("Reconstructing individual counts for the development pairs and D controls.", flush=True)
        doubles = variance_measure_cells(args.data_dir, frozen, pairs, markers)
    else:
        with gzip.open(args.development_cells, "rb") as stream:
            digest = hashlib.file_digest(stream, "sha256").hexdigest()
        if digest != "59eb6008a6726e503a42a6a2d573b6797318478b7a9c71c89d360b648b8f2dd2":
            raise ValueError("Unexpected notebook development counts.")
        doubles = pd.read_csv(args.development_cells, keep_default_na=False)
    draws = 300
    arrays, checks = variance_measure_arrays(
        singles, doubles, panels, pairs, frozen, pd.read_csv(paths["responses.csv"]),
        pd.read_csv(paths["development-labels.csv"]), draws,
    )
    output.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output) as scratch:
        stage = Path(scratch)
        archive = stage / "measurements.npz"
        np.savez_compressed(archive, **arrays)
        receipt = {
            "input_sha256": INPUT_SHA256, "geo_sha256": {k: v["sha256"] for k, v in frozen["source_files"].items()},
            "output_sha256": {archive.name: hashlib.sha256(archive.read_bytes()).hexdigest()},
            "draws": draws, "checks": checks, "numpy": np.__version__, "pandas": pd.__version__,
            "resampling": "Draw cells with replacement within each condition, lane and full guide label at its original size.",
            "dependence": "Each draw shares reference cells across conditions and parent scores across pairs. S and D use separate streams.",
            "score": "Native log2 CPM shifts versus library-weighted lane controls, pseudocount 0.05 CPM, equal marker weights.",
            "arrays": {k: list(v.shape) for k, v in arrays.items()},
        }
        (stage / "manifest.json").write_text(json.dumps(receipt, indent=2) + "\n")
        archive.replace(output / archive.name)
        (stage / "manifest.json").replace(output / "manifest.json")
    print((output / "manifest.json").resolve())


if __name__ == "__main__":
    variance_measure_cli()
