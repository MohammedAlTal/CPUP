"""Adjudicate 192 scale-persistent Norman development responses and rank 32 frozen RNA programs."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from .candidate_checks import candidate_checks
from .half_directions import half_directions
from .program_ranks import program_ranks
from .reciprocal_discovery import reciprocal_discovery
from .review_inputs import review_inputs


def main():
    """Replay the prespecified half-cell criteria and publish the ranked programs with event-level evidence."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--half-dir", type=Path, help="Folder with half-manifest.json and half-residuals.csv.gz")
    parser.add_argument("--output-dir", type=Path)
    args = parser.parse_args()
    release = args.root / "results/program_repeatability"
    output = args.output_dir or release
    half_dir = args.half_dir or release
    halves, frozen, programs, candidates, inputs = review_inputs(args.root, half_dir)
    scored, adaptive = half_directions(halves, frozen)
    decisions, splits = candidate_checks(scored, candidates)
    ranks, counts = program_ranks(programs, decisions, splits, scored)
    order = ["program_id", "direction", "weakest_ratio", "pair_id"]
    decisions = decisions.sort_values(order, ascending=[True, True, False, True])
    confirmed = decisions.loc[decisions.confirmed]
    tables = {"program-ranking.csv": ranks, "candidate-adjudications.csv": decisions, "confirmed-responses.csv": confirmed,
              "seed-program-counts.csv": counts, "candidate-seed-checks.csv.gz": splits,
              "half-cutoffs.csv.gz": adaptive, "reciprocal-check.csv": reciprocal_discovery(scored)}
    output.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output) as directory:
        stage = Path(directory)
        for name, table in tables.items():
            compression = {"method": "gzip", "mtime": 0} if name.endswith(".gz") else None
            table.to_csv(stage / name, index=False, compression=compression, float_format="%.15g")
        receipt = {"protocol_commit": "8b20fc0964869c86d42c93e7dee64b5e22afbfdb", **inputs,
                   "primary": "Seed 4480. Both halves strictly exceed all four original outer-training cutoffs in the original direction.",
                   "official_rank": "Confirmed nominated responses divided by 104 eligible pairs per program. Equal counts share competition rank. Display ties alphabetically.",
                   "resplits": "Seeds 4480 through 4489 reuse the same cells. At least eight successful partitions defines the split-stability sensitivity.",
                   "adaptive_cutoffs": "Within each half and seed, the four other archived folds supply each program/readout's 90th percentile absolute residual.",
                   "independent_discovery_check": "Across the 3328 eligible responses, discover in A and score in B, and vice versa, using adaptive cutoffs.",
                   "nominations": len(decisions), "confirmed": len(confirmed), "programs": len(ranks),
                   "output_sha256": {name: sha256((stage / name).read_bytes()).hexdigest() for name in tables}}
        (stage / "ranking-manifest.json").write_text(json.dumps(receipt, indent=2) + "\n")
        for name in [*tables, "ranking-manifest.json"]:
            (stage / name).replace(output / name)
    print(f"Ranked {len(ranks)} programs. {len(confirmed)} of {len(decisions)} nominated responses confirmed.")


if __name__ == "__main__":
    main()
