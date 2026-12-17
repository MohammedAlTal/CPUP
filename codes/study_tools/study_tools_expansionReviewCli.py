import argparse
import hashlib
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

from .candidate_control_coverage import candidate_control_coverage
from .external_activation_inventory import external_activation_inventory


def expansion_review_cli() -> None:
    """Replay the control-only candidate review and the independent screen inventory."""
    cache = Path.home() / ("Library/Caches" if sys.platform == "darwin" else ".cache") / "cdse"
    parser = argparse.ArgumentParser(description="Audit candidate K562 RNA panels and an external screen's metadata.")
    parser.add_argument("--root", type=Path, default=Path.cwd(), help="CDSE repository root")
    parser.add_argument("--norman-dir", type=Path, default=cache / "GSE133344")
    parser.add_argument("--output-dir", type=Path, help="Defaults to results/expansion_review under --root")
    args = parser.parse_args()
    target_dir = args.output_dir or args.root / "results/expansion_review"
    coverage = candidate_control_coverage(args.root, args.norman_dir)
    counts, markers, external = external_activation_inventory(args.root)
    target_dir.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=target_dir) as temporary:
        stage = Path(temporary)
        tables = {"candidate-control-coverage.csv": coverage, "external-activation-targets.csv": counts,
                  "external-marker-axis.csv": markers}
        for filename, table in tables.items():
            table.to_csv(stage / filename, index=False, float_format="%.10g")
        split = json.loads((args.root / "results/pair_split/manifest.json").read_text())
        manifest = {"status": "candidate_feasibility_review", "norman_matrix_sha256": split["source_files"]["matrix"]["sha256"],
                    "norman_s_controls": split["control_pools"]["S"], "external_metadata": external,
                    "sha256": {name: hashlib.sha256((stage / name).read_bytes()).hexdigest() for name in tables}}
        (stage / "feasibility-manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
        for filename in [*tables, "feasibility-manifest.json"]:
            (stage / filename).replace(target_dir / filename)
    print(target_dir)


if __name__ == "__main__":
    expansion_review_cli()
