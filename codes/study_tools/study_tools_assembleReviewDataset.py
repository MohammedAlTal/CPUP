import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from .marker_dispositions import marker_dispositions
from .norman_release import GEO_BASE_URL, GEO_FILES
from .prepare_next_step_inputs import prepare_next_step_inputs


def assemble_review_dataset(
    panel_path: Path, data_dir: Path, output_dir: Path, chunk_size: int = 500_000,
) -> dict[str, Path]:
    """Extract the proposed panel counts, validate the marker decisions and publish the review files."""
    panel_bytes = Path(panel_path).read_bytes()
    definition = json.loads(panel_bytes)
    reference = definition["coverage_reference"]
    if reference != {
        "pool": "S", "seed": 4480, "minimum_cpm": 1, "minimum_detection_percent": 5,
        "exclude_direct_screen_targets": True, "minimum_markers_for_score": 4,
    }:
        raise ValueError("The panel reference rules differ from the implemented S-control audit.")
    panels = definition["panels"]
    symbols = list(dict.fromkeys(symbol for panel in panels for symbol in panel["candidates"]))
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output_dir) as pending:
        stage = Path(pending)
        evidence, counts, counts_info = prepare_next_step_inputs(data_dir, stage, symbols, chunk_size)
        decisions = marker_dispositions(definition, evidence)
        membership = set(next(panel["markers"] for panel in panels if panel["id"] == "erythroid_output"))
        gate = definition["erythroid_predeclared_gate"]
        if len(membership) < gate["minimum_eligible"] or any(
            membership.isdisjoint(group) for group in gate["require_one_from_each_group"].values()
        ):
            raise ValueError("The proposed erythroid panel fails its gene-count or biological coverage rule.")
        for variant in definition["sensitivity_only"]:
            original = decisions[decisions["source_panel"].eq(variant["source_panel"])]
            eligible = set(original.loc[original["eligible"], "marker"])
            if len(variant["markers"]) != len(eligible) or set(variant["markers"]) != eligible:
                raise ValueError(f"The broad sensitivity panel differs from its eligible markers: {variant['id']}")

        artifacts = {
            "counts": counts, "panels": stage / "panels.json", "markers": stage / "marker-decisions.csv",
            "evidence": stage / "s-control-evidence.csv",
        }
        artifacts["panels"].write_bytes(panel_bytes)
        evidence.to_csv(artifacts["evidence"], index=False, float_format="%.9f", lineterminator="\n")
        decisions.to_csv(artifacts["markers"], index=False, float_format="%.9f", lineterminator="\n")
        inputs = {}
        for filename, size in GEO_FILES.values():
            with (Path(data_dir) / filename).open("rb") as source:
                inputs[filename] = {"url": GEO_BASE_URL + filename, "bytes": size,
                                    "sha256": hashlib.file_digest(source, "sha256").hexdigest()}
        files = {}
        for path in artifacts.values():
            with path.open("rb") as source:
                files[path.name] = {"bytes": path.stat().st_size,
                                    "sha256": hashlib.file_digest(source, "sha256").hexdigest()}
        manifest = {
            "version": definition["version"], "status": definition["status"],
            "release": definition["source_release"], "inputs": inputs, "reference": reference,
            "counts": counts_info, "files": files,
        }
        artifacts["manifest"] = stage / "manifest.json"
        artifacts["manifest"].write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
        # Publish only after validation, with the manifest available last.
        for path in artifacts.values():
            path.replace(output_dir / path.name)
    return {name: output_dir / path.name for name, path in artifacts.items()}
