import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

from .benchmark_archive import HASHES, benchmark_archive
from .benchmark_interaction_scores import benchmark_interaction_scores


def benchmark_interactions():
    """Rebuild Figure 1c reference curves or replay the extra gene-wise ridge entry offline."""
    parser = argparse.ArgumentParser(description="Rank held-out gene-pair interaction retrieval against Figure 1c.")
    parser.add_argument("--input-dir", type=Path, default=Path("results/published_benchmark"))
    parser.add_argument("--output-dir", type=Path, default=Path("results/published_benchmark"))
    parser.add_argument("--cache", type=Path, default=Path.home() / "Library/Caches/cdse/benchmark")
    parser.add_argument("--from-archive", action="store_true")
    args = parser.parse_args()
    out = args.output_dir
    out.mkdir(parents=True, exist_ok=True)
    if args.from_archive:
        profiles, splits, _, archived = benchmark_archive(args.cache)
        source = pd.read_excel(args.cache / "41592_2025_2772_MOESM3_ESM.xlsx", sheet_name="Panel C", engine="openpyxl")
    else:
        base = args.input_dir
        receipt = json.loads((base / "archive-audit.json").read_text())
        checks = json.loads((base / "interaction-audit.json").read_text())
        if receipt["original_sha256"] != HASHES or checks["verified_curve_points"] != 808:
            raise ValueError("Unexpected archive audit.")
        for name in ("profiles.npz", "splits.csv", "published-curves.csv"):
            expected = checks["reference_sha256"] if name == "published-curves.csv" else receipt["compact_sha256"][name]
            if hashlib.sha256((base / name).read_bytes()).hexdigest() != expected:
                raise ValueError(f"Compact interaction input changed: {name}")
        with np.load(base / "profiles.npz", allow_pickle=False) as data:
            profiles = pd.DataFrame(data["expression"], index=data["condition"], columns=data["genes"])
        splits = pd.read_csv(base / "splits.csv")
        source = pd.read_csv(base / "published-curves.csv", float_precision="round_trip")
        archived = None
    table, audit = benchmark_interaction_scores(profiles, splits, source, archived)
    if args.from_archive:
        source.to_csv(out / "published-curves.csv", index=False)
        audit["reference_sha256"] = hashlib.sha256((out / "published-curves.csv").read_bytes()).hexdigest()
        (out / "interaction-audit.json").write_text(json.dumps(audit, indent=2, sort_keys=True) + "\n")
    table.to_csv(out / "interaction-curves.csv", index=False)
    print(table.loc[table.fdp.isin([0.1, 0.2, 0.5])].to_string(index=False))


if __name__ == "__main__":
    benchmark_interactions()
