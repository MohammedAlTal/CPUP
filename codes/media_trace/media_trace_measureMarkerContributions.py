"""Trace four prespecified Wessels responses to program markers and both physical guide orders."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

from ..knockdown_replication.knockdown_lanes import knockdown_lanes
from ..knockdown_replication.measurement_sources import measurement_sources
from .followup_inputs import followup_inputs
from .marker_view import marker_view
from .selected_marker_cells import selected_marker_cells
from .verify_program_views import verify_program_views


def main():
    """Measure each marker's contribution in the pooled cells and the four ordered-guide reference views."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--wessels-h5ad", type=Path)
    parser.add_argument("--wessels-geo", type=Path, default=Path.home() / "Library/Caches/cdse" /
                        "GSE213957_THP1-CaRPool-seq_and_GSE213957_HEX293FTstabRNA.tar.gz")
    parser.add_argument("--output-dir", type=Path)
    args = parser.parse_args()
    root = args.root.resolve()
    source = args.wessels_h5ad or root / "data/h5ad/WesselsSatija2023.h5ad"
    output = args.output_dir or root / "results/mediator_followup"
    measurement_inputs = measurement_sources(root, source, args.wessels_geo)
    events, ordered, pairs, release_inputs = followup_inputs(root)
    cells, counts, genes, markers = selected_marker_cells(root, source, args.wessels_geo, pairs, events)
    all_cells = np.ones(len(cells), dtype=bool)
    first = cells.half_a.to_numpy(dtype=bool)
    is_double = cells.condition_role.eq("development").to_numpy()
    views = [("pooled", 0, "full", all_cells)]
    for name, side, reference in (("A", 1, first), ("B", 2, ~first)):
        for assignment, order in (("primary", side), ("swapped", 3 - side)):
            selected = (~is_double & reference) | (is_double & cells.order.eq(order).to_numpy())
            views.append((assignment, order, name, selected))
    records = []
    for assignment, order, parent_half, selected in views:
        lanes = knockdown_lanes(cells, counts, genes, selected)
        records.append(marker_view(lanes, cells, selected, genes, markers, events, assignment, order, parent_half))
    components = pd.concat(records, ignore_index=True)
    programs, summary = verify_program_views(components, events, ordered)
    tables = {"marker-contributions.csv": components, "program-views.csv": programs, "order-summary.csv": summary}
    output.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output) as tmp:
        stage = Path(tmp)
        for name, table in tables.items():
            table.to_csv(stage / name, index=False, float_format="%.17g")
        manifest = {"followup_design_commit": "9ea024b87d7fdff4604ca2d5bda82aa8b54c4f0a",
                    "replication_commit": "5896032672cbcec532221a2e2ab8343517c21610",
                    "measurement_input_sha256": measurement_inputs, "replication_input_sha256": release_inputs,
                    "assignment": "Primary: first guide order with A and second with B. Swapped: first with B and second with A.",
                    "parent_half": "Independent cell partition of both singles and S/D controls for seed 4500.",
                    "physical_order": "First or reversed Wessels guide construct in the frozen lexical order. Zero denotes pooled.",
                    "weight": "Frozen marker weight. Native contributions sum to measured minus expected program response.",
                    "marker_rows": len(components), "reconstructed_program_residuals": len(programs),
                    "output_sha256": {name: sha256((stage / name).read_bytes()).hexdigest() for name in tables}}
        (stage / "marker-measurement-manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
        for filename in [*tables, "marker-measurement-manifest.json"]:
            (stage / filename).replace(output / filename)
    print(f"Reconstructed {len(programs)} program measurements from {len(components)} weighted marker contributions.")


if __name__ == "__main__":
    main()
