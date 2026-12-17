import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from .write_descriptive_panel_views import write_descriptive_panel_views
from .write_program_co_response import write_program_co_response


def program_graph_analysis(measurement_dir: Path, panel_path: Path, output_dir: Path) -> dict[str, Path]:
    """Verify the single-response inputs and draw one correlation view for each reviewed panel."""
    measurement_dir, panel_path, output_dir = Path(measurement_dir), Path(panel_path), Path(output_dir)
    if output_dir.resolve() in {measurement_dir.resolve(), panel_path.parent.resolve()}:
        raise ValueError("Choose a figure directory separate from the input directories.")
    panel_digest = hashlib.sha256(panel_path.read_bytes()).hexdigest()
    if panel_digest != "708cc4e0ca9a42891f8551cd4189fc377eb55e3998cd3d59060960ea27c4275c":
        raise ValueError("The panel definition differs from the signed-off k562-review-v1 version.")
    expected = {
        "responses.csv": "2a1e52f5d9384940b0460f857e645a102fed7a87c3ed068f958fddd232eb0cee",
        "marker-effects.csv": "1b47854cb7efa3ab1334b833bf956add0dbd9492f4aee9efdea1f28b32e2a33c",
    }
    measurement_manifest = measurement_dir / "manifest.json"
    if measurement_manifest.is_file():
        release = json.loads(measurement_manifest.read_bytes())
        if (release["panel_version"] != "k562-review-v1" or release["n_targets"] != 105
                or release["input_sha256_uncompressed_contents"]["panels.json"] != panel_digest):
            raise ValueError("The single-response release does not match the reviewed panel and target cohort.")
        expected = {name: release["output_sha256"][name] for name in expected}
    for name, digest in expected.items():
        if hashlib.sha256((measurement_dir / name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"The single-response table differs from its recorded checksum: {name}")

    output_dir.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output_dir) as temporary:
        stage = Path(temporary)
        files = write_program_co_response(measurement_dir, panel_path, stage)
        files.update(write_descriptive_panel_views(measurement_dir, panel_path, stage))
        manifest = {
            "source": "Norman GSE133344, measured single-activation responses",
            "panel_version": "k562-review-v1", "input_sha256": {"panels.json": panel_digest, **expected},
            "n_targets": 105, "statistic": "Pairwise Spearman rank correlation of signed response across targets",
            "primary_figures": "Focal primary program and the three other primary programs",
            "exploratory_figure": "Cytokine component score compared with each primary score",
            "descriptive_figures": "Individual marker shifts compared with each primary score",
            "output_sha256": {name: hashlib.sha256(path.read_bytes()).hexdigest() for name, path in sorted(files.items())},
        }
        files["manifest.json"] = stage / "manifest.json"
        files["manifest.json"].write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
        for name, path in files.items():
            destination = output_dir / name
            destination.parent.mkdir(parents=True, exist_ok=True)
            path.replace(destination)
    return {name: output_dir / name for name in files}
