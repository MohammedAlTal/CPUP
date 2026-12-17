"""Write eligibility, per-gene exclusions, overlap and input hashes from frozen S-control tables."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
from .align_review import align_review, MINIMUM_MARKERS
from .gene_decision import MINIMUM_CPM, MINIMUM_DETECTION
from .panel_overlap import panel_overlap
from .write_records import write_records


def main() -> None:
    """Build the review tables, then record input and output checksums."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--definitions", type=Path, default=Path("results/shared_program_definitions/definitions.csv"))
    parser.add_argument("--control-qc", type=Path, default=Path("results/shared_programs/control-gene-qc.csv"))
    parser.add_argument("--biology", type=Path, default=Path("data/program-panels/shared-manual/interpretations.csv"))
    parser.add_argument("--registry", type=Path, default=Path("data/csv/ALL_panels_validated.csv"))
    parser.add_argument("--output", type=Path, default=Path("results/shared_program_definitions"))
    args = parser.parse_args()
    tables = []
    checksums = {}
    for name, path in (("definitions", args.definitions), ("control_qc", args.control_qc), ("biology", args.biology)):
        with path.open(encoding="utf-8", newline="") as stream:
            tables.append(list(csv.DictReader(stream)))
        checksums[name] = hashlib.sha256(path.read_bytes()).hexdigest()
    panels, markers = align_review(*tables)
    files = {"panel-review.csv": panels, "gene-membership.csv": markers, "marker-overlap.csv": panel_overlap(panels)}
    for filename, records in files.items():
        write_records(args.output / filename, records)
    registry_hash = hashlib.sha256(args.registry.read_bytes()).hexdigest() if args.registry.is_file() else None
    receipt = {"cohorts": ["norman", "wessels"], "family": "A_manual", "unit": "exact source symbol",
               "minimum_s_control_cpm": MINIMUM_CPM, "minimum_s_control_detection_fraction": MINIMUM_DETECTION,
               "minimum_markers": MINIMUM_MARKERS, "technical_screen": "each S pool, unique endogenous, no direct target in either",
               "legacy_flags_used_in_eligibility": False, "direct_outcome_input": "none",
               "marker_sign": "equal positive transcript change", "source_registry_sha256_if_available": registry_hash,
               "input_sha256": checksums, "output_sha256": {f: hashlib.sha256((args.output / f).read_bytes()).hexdigest() for f in files},
               "candidate_programs": len(panels), "scorable_programs": sum(p["eligible_for_scoring"] for p in panels),
               "biological_validation_status": "provisional manual interpretation; independent review pending"}
    (args.output / "manifest.json").write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
