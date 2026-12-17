import argparse
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

from .benchmark_archive import HASHES, benchmark_archive
from .benchmark_diagnostics import benchmark_diagnostics
from .benchmark_evaluate import benchmark_evaluate
from .benchmark_ranking import benchmark_ranking
from .fit_ridge_fold import RIDGE_PENALTY


def benchmark_cli():
    """Reproduce the gene-level comparison from the compact input or directly from the original archive."""
    parser = argparse.ArgumentParser(description="Run the Ahlmann-Eltze Norman double benchmark.")
    parser.add_argument("--input-dir", type=Path, default=Path("results/published_benchmark"))
    parser.add_argument("--output-dir", type=Path, default=Path("results/published_benchmark"))
    parser.add_argument("--cache", type=Path, default=Path.home() / "Library/Caches/cdse/benchmark")
    parser.add_argument("--from-archive", action="store_true", help="Read pinned RDS and Excel files, downloading if needed.")
    args = parser.parse_args()
    out = args.output_dir
    out.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=out) as temporary:
        stage = Path(temporary)
        if args.from_archive:
            profiles, splits, source, archived = benchmark_archive(args.cache)
            np.savez_compressed(stage / "profiles.npz", condition=profiles.index.to_numpy(dtype=str),
                                genes=profiles.columns.to_numpy(dtype=str), expression=profiles.to_numpy())
            splits.to_csv(stage / "splits.csv", index=False)
            source.to_csv(stage / "published-scores.csv", index=False)
        else:
            inputs = args.input_dir
            receipt = json.loads((inputs / "archive-audit.json").read_text())
            if receipt["original_sha256"] != HASHES or receipt["matched_source_rows"] != 2790:
                raise ValueError("Unexpected benchmark archive receipt.")
            for name in ("profiles.npz", "splits.csv", "published-scores.csv"):
                if hashlib.sha256((inputs / name).read_bytes()).hexdigest() != receipt["compact_sha256"][name]:
                    raise ValueError(f"Compact benchmark input changed: {name}")
            with np.load(inputs / "profiles.npz", allow_pickle=False) as data:
                profiles = pd.DataFrame(data["expression"], index=data["condition"], columns=data["genes"])
            splits = pd.read_csv(inputs / "splits.csv")
            source = pd.read_csv(inputs / "published-scores.csv", float_precision="round_trip")
            archived = None
        scores, audit = benchmark_evaluate(profiles, splits, source, archived)
        if args.from_archive:
            audit["original_sha256"] = HASHES
            audit["compact_sha256"] = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(stage.iterdir())}
            audit["gene_ridge_penalty"] = RIDGE_PENALTY
            audit["source"] = "https://doi.org/10.1038/s41592-025-02772-6"
            audit["archive"] = "https://doi.org/10.5281/zenodo.16092690"
            (stage / "archive-audit.json").write_text(json.dumps(audit, indent=2, sort_keys=True) + "\n")
        frames = {"ranking.csv": benchmark_ranking(scores), "split-ranking.csv": benchmark_ranking(scores, True),
                  "scores.csv": scores, **benchmark_diagnostics(profiles, splits, scores)}
        for name, frame in frames.items():
            frame.to_csv(stage / name, index=False, lineterminator="\n")
        for path in sorted(stage.iterdir()):
            path.replace(out / path.name)
    print(frames["ranking.csv"].to_string(index=False))


if __name__ == "__main__":
    benchmark_cli()
