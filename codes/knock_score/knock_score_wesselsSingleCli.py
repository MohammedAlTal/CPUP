import argparse
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import h5py
import pandas as pd

from .panel_registry_shifts import panel_registry_shifts
from .wessels_single_cells import wessels_single_cells
from .wessels_single_counts import wessels_single_counts
from .wessels_single_screen import wessels_single_screen


def wessels_single_cli() -> None:
    """Screen Wessels manual and Hallmark measurements using supported singles and S controls."""
    parser = argparse.ArgumentParser(description="Check THP-1 panel repeatability across single-gene knockdowns.")
    parser.add_argument("--source", type=Path, default=Path("data/h5ad/WesselsSatija2023.h5ad"))
    parser.add_argument("--registry", type=Path, default=Path("data/csv/ALL_panels_validated.csv"))
    parser.add_argument("--output-dir", type=Path, default=Path("results/wessels_singles"))
    args = parser.parse_args()
    registry = pd.read_csv(args.registry, usecols=["dataset", "family", "program", "genes", "n_genes"],
                           keep_default_na=False)
    programs = registry[registry.dataset.eq("wessels") & registry.family.isin(["A_manual", "B_hallmark"])]
    if programs.duplicated(["family", "program"]).any() or set(programs.family) != {"A_manual", "B_hallmark"}:
        raise ValueError("Expected unique Wessels manual and Hallmark lists.")
    candidates = set(programs.genes.str.split(";").explode())
    seed = 4480
    with h5py.File(args.source, "r") as handle:
        selected, assignment, support = wessels_single_cells(handle, seed)
        cells, counts, coverage = wessels_single_counts(handle, selected, support.index, candidates)
    targets, shifts = panel_registry_shifts(cells, counts, coverage.index)
    if not targets.equals(support.index[support.used]):
        raise ValueError("The supported Wessels targets and measured targets differ.")
    paired = support.loc[targets, "occurs_in_pair"].to_numpy()
    screen = wessels_single_screen(programs, coverage, shifts, paired)
    alternate = cells.assign(library_umis=cells.published_rna_umis)
    alternate_targets, alternate_shifts = panel_registry_shifts(alternate, counts, coverage.index)
    if not alternate_targets.equals(targets):
        raise ValueError("The RNA denominator check must use the same single conditions.")
    sensitivity = wessels_single_screen(programs, coverage, alternate_shifts, paired)
    screen["published_denominator_rho"] = sensitivity.median_cell_half_rho
    screen["absolute_rho_change"] = (screen.published_denominator_rho - screen.median_cell_half_rho).abs()
    summary = screen.groupby("family").agg(
        supplied=("program", "size"), scored=("scored", "sum"),
        median_panel_repeatability=("median_cell_half_rho", "median"),
        median_parent_only_repeatability=("median_parent_only_rho", "median"),
        minimum_panel_repeatability=("median_cell_half_rho", "min"),
        maximum_panel_repeatability=("median_cell_half_rho", "max"),
        maximum_denominator_change=("absolute_rho_change", "max"),
    ).reset_index()
    tables = {"summary": summary, "panel-qc": screen, "control-roles": assignment,
              "single-support": support.reset_index()}
    digest = hashlib.sha256(cells.to_csv(index=False).encode())
    digest.update(coverage.to_csv().encode())
    for array in (counts.indptr, counts.indices, counts.data):
        digest.update(array.tobytes())
    manifest = {
        "source": args.source.name, "selected_input_sha256": digest.hexdigest(),
        "registry_sha256": hashlib.sha256(args.registry.read_bytes()).hexdigest(),
        "selection": "All supplied Wessels A_manual and B_hallmark rows. Single labels with at least 30 cells.",
        "rna_columns_zero_based": "[0, 20631)", "excluded_tail_columns": 421,
        "screen": "Unique non-target symbols including VPRBP/DCAF1 exclusion, S detection >=5% and CPM >=1.",
        "minimum_panel_size": 4, "candidate_genes": len(candidates), "eligible_candidate_genes": len(coverage),
        "control_seed": seed, "source_row_indexing": "Zero-based H5AD observation index.",
        "control_pools": assignment.pool.value_counts().sort_index().to_dict(),
        "s_controls_by_lane": assignment.loc[assignment.pool.eq("S"), "gemgroup"].value_counts().sort_index().to_dict(),
        "single_cells": int(cells.condition_role.eq("single").sum()), "single_conditions": len(targets),
        "single_conditions_in_pairs": int(paired.sum()), "cell_half_seeds": list(range(4500, 4510)),
        "denominator_check": "Replace endogenous totals with obs/ncounts, holding cells, splits and markers fixed.",
        "score": "Mean marker log2 ratio of pooled RNA CPM to library-weighted lane controls, pseudocount 0.05.",
        "output_sha256": {},
    }
    args.output_dir.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=args.output_dir) as scratch:
        stage = Path(scratch)
        for name, table in tables.items():
            path = stage / f"{name}.csv"
            table.to_csv(path, index=False, float_format="%.12g")
            manifest["output_sha256"][path.name] = hashlib.sha256(path.read_bytes()).hexdigest()
        (stage / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
        for name in [*manifest["output_sha256"], "manifest.json"]:
            (stage / name).replace(args.output_dir / name)
    print((args.output_dir / "summary.csv").resolve())


if __name__ == "__main__":
    wessels_single_cli()
