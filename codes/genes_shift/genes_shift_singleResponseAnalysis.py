import gzip
import hashlib
import json
import platform
from importlib.metadata import version
from pathlib import Path
from tempfile import TemporaryDirectory

import pandas as pd

from .measure_single_responses import measure_single_responses
from .render_single_response_figures import render_single_response_figures


def single_response_analysis(input_dir: Path, output_dir: Path) -> dict[str, Path]:
    """Verify the frozen inputs, measure the single responses and publish the tables and figures."""
    input_dir, output_dir = Path(input_dir), Path(output_dir)
    if input_dir.resolve() == output_dir.resolve():
        raise ValueError("Choose separate input and output directories to preserve the signed-off release.")
    expected = {
        "panels.json": "708cc4e0ca9a42891f8551cd4189fc377eb55e3998cd3d59060960ea27c4275c",
        "s-control-evidence.csv": "e23db42325b0b4ce449298f04590a23c22d95d0a0663d4e9a34911ea2158f1d3",
        "single-and-control-counts.csv.gz": "012975c73baedcf2bf8282a51c3b09a1ac032c41b9577bdb40aafec0572a744e",
    }
    for name, digest in expected.items():
        path = input_dir / name
        opener = gzip.open if name.endswith(".gz") else open
        with opener(path, "rb") as source:
            if hashlib.file_digest(source, "sha256").hexdigest() != digest:
                raise ValueError(f"Input differs from the approved k562-review-v1 release: {name}")
    panel_path = input_dir / "panels.json"
    panels = json.loads(panel_path.read_bytes())
    evidence = pd.read_csv(input_dir / "s-control-evidence.csv")
    tables = measure_single_responses(input_dir / "single-and-control-counts.csv.gz", panel_path)
    output_dir.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output_dir) as pending:
        stage = Path(pending)
        for name, table in tables.items():
            table.to_csv(stage / (name.replace("_", "-") + ".csv"), index=False, float_format="%.15g",
                         lineterminator="\n")
        render_single_response_figures(tables, panels, evidence, stage / "figures")
        files = {}
        for path in sorted(stage.rglob("*")):
            if path.is_file():
                with path.open("rb") as source:
                    files[path.relative_to(stage).as_posix()] = hashlib.file_digest(source, "sha256").hexdigest()
        manifest = {
            "panel_version": panels["version"], "panel_status_for_measurement": "approved_by_project_owner",
            "input_sha256_uncompressed_contents": expected, "dataset": "Norman GSE133344 filtered, singles and S",
            "n_targets": int(tables["responses"]["target"].nunique()),
            "cell_counts": tables["lane_qc"].groupby("condition_role")["n_cells"].sum().to_dict(),
            "primary_panel_ids": [panel["id"] for panel in panels["panels"] if panel["role"] == "primary"],
            "pseudocount_cpm": 0.05, "split_seeds": sorted(tables["half_scores"]["seed"].unique().tolist()),
            "repeatability": "Uncorrected Spearman rank correlation across targets between disjoint cell halves.",
            "omission_change": "Reduced minus full score. Reversals have strictly opposite signs.",
            "table_rows": {key: len(table) for key, table in tables.items()},
            "python": platform.python_version(),
            "packages": {key: version(key) for key in ("numpy", "pandas", "matplotlib", "networkx")},
            "output_sha256": files,
        }
        (stage / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
        for name in [*files, "manifest.json"]:
            destination = output_dir / name
            destination.parent.mkdir(parents=True, exist_ok=True)
            (stage / name).replace(destination)
    return {name: output_dir / name for name in [*files, "manifest.json"]}
