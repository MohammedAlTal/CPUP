import argparse
import hashlib
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import matplotlib as mpl
import pandas as pd

from .panel_registry_counts import panel_registry_counts
from .panel_registry_figure import panel_registry_figure
from .panel_registry_reference import panel_registry_reference
from .panel_registry_screen import panel_registry_screen
from .panel_registry_shifts import panel_registry_shifts
from .panel_registry_summary import panel_registry_summary
from .response_figure_style import FIGURE_STYLE


def panel_registry_cli() -> None:
    """Audit all three panel registries and assess Norman marker sets on single activations and S controls."""
    cache = Path.home() / ("Library/Caches" if sys.platform == "darwin" else ".cache") / "cdse"
    parser = argparse.ArgumentParser(description="Review the supplied panels and rerun Norman single-target diagnostics.")
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--registry", type=Path, help="Defaults to data/csv/ALL_panels_validated.csv")
    parser.add_argument("--context", type=Path, help="Defaults to html/BMEN4480_Program_Panel_Contexts.html")
    parser.add_argument("--norman-dir", type=Path, default=cache / "GSE133344")
    parser.add_argument("--output-dir", type=Path, help="Defaults to results/panel_registry")
    args = parser.parse_args()
    registry_path = args.registry or args.root / "data/csv/ALL_panels_validated.csv"
    context = args.context or args.root / "html/BMEN4480_Program_Panel_Contexts.html"
    release = args.root / "data/program-panels/k562-review-v1"
    output = args.output_dir or args.root / "results/panel_registry"
    registry = pd.read_csv(registry_path, keep_default_na=False)
    panels = json.loads((release / "panels.json").read_text())["panels"]
    tables = panel_registry_summary(registry, context, panels)
    if not tables["v1-correspondence"].exact_members.all():
        raise ValueError("Original panel membership differs in the supplied registry.")
    cells, counts, coverage = panel_registry_counts(args.root, args.norman_dir)
    targets, shifts = panel_registry_shifts(cells, counts, coverage.index)
    tables["norman-screen"], checks = panel_registry_screen(args.root, registry, coverage, targets, shifts)
    primary = {gene for panel in panels if panel["role"] == "primary" for gene in panel["markers"]}
    tables["candidate-reference"] = panel_registry_reference(coverage, shifts, primary)
    response_dir = args.root / "results/single_responses"
    sources = [registry_path, context, release / "manifest.json", release / "panels.json",
               response_dir / "responses.csv", response_dir / "half-scores.csv"]
    receipt = {
        "source_sha256": {path.name: hashlib.sha256(path.read_bytes()).hexdigest() for path in sources},
        "raw_source_manifest": "data/program-panels/k562-review-v1/manifest.json",
        "role": "Exploratory single-target diagnostics across every supplied Norman list, regardless of usable",
        "s_controls": int(cells.condition_role.eq("S_control").sum()), "singles": int(cells.condition_role.eq("single").sum()),
        "targets": len(targets), "eligible_background_genes": len(coverage), "v1_reproduction": checks,
        "cell_half_seeds": list(range(4500, 4510)), "matched_set_seed": 4520, "matched_set_neighbors": 50,
        "output_sha256": {},
    }
    output.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output) as temporary, mpl.rc_context(FIGURE_STYLE):
        stage = Path(temporary)
        for name, table in tables.items():
            path = stage / f"{name}.csv"
            table.to_csv(path, index=False, float_format="%.12g")
            receipt["output_sha256"][path.name] = hashlib.sha256(path.read_bytes()).hexdigest()
        figure = panel_registry_figure(tables["norman-screen"])
        for ext, metadata in (("png", {"Software": "CDSE"}), ("svg", {"Creator": "CDSE", "Date": None})):
            path = stage / f"norman-repeatability.{ext}"
            figure.savefig(path, dpi=400, metadata=metadata)
            receipt["output_sha256"][path.name] = hashlib.sha256(path.read_bytes()).hexdigest()
        figure.clear()
        (stage / "registry-audit.json").write_text(json.dumps(receipt, indent=2) + "\n")
        for filename in [*receipt["output_sha256"], "registry-audit.json"]:
            (stage / filename).replace(output / filename)
    print((output / "registry-audit.json").resolve())


if __name__ == "__main__":
    panel_registry_cli()
