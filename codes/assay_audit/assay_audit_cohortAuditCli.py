import argparse
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import h5py
import pandas as pd

from .cohort_audit_counts import cohort_audit_counts
from .cohort_audit_external import cohort_audit_external
from .cohort_audit_norman import cohort_audit_norman
from .cohort_audit_wessels_geo import cohort_audit_wessels_geo

SOURCES = {
    "norman": ("norman_2019_raw.h5ad", "X"),
    "wessels": ("WesselsSatija2023.h5ad", "X"),
    "combosciplex": ("combosciplex.h5ad", "layers/counts"),
}


def cohort_audit_cli() -> None:
    """Audit source counts and named parent support without measuring double responses."""
    parser = argparse.ArgumentParser(description="Check local cohort support against the Norman rules.")
    parser.add_argument("--data-dir", type=Path, default=Path("data/h5ad"))
    parser.add_argument("--registry", type=Path, default=Path("data/csv/ALL_panels_validated.csv"))
    parser.add_argument("--frozen-dir", type=Path, default=Path("results/pair_split"))
    parser.add_argument("--wessels-metadata", type=Path, help="Original GSE213957 THP-1 metadata TSV.gz")
    parser.add_argument("--output-dir", type=Path, default=Path("results/cohort_audit"))
    args = parser.parse_args()
    registry = pd.read_csv(args.registry)
    receipt = {"registry_sha256": hashlib.sha256(args.registry.read_bytes()).hexdigest(), "cohorts": {}}
    summaries, external_pairs = [], []
    for dataset, (filename, layer) in SOURCES.items():
        path = args.data_dir / filename
        with h5py.File(path, "r") as handle:
            totals, genes = cohort_audit_counts(handle[layer])
            if dataset == "norman":
                audit = cohort_audit_norman(handle, totals, args.frozen_dir)
            else:
                audit = cohort_audit_external(handle, dataset, totals, genes)
            symbols, singles, pairs, controls, details = audit
            if dataset == "wessels" and args.wessels_metadata:
                details["geo_metadata"] = cohort_audit_wessels_geo(handle, args.wessels_metadata)
        with path.open("rb") as source:
            details["sha256"] = hashlib.file_digest(source, "sha256").hexdigest()
        details.update(file=filename, count_matrix=layer, count_sum=int(totals.sum()))
        panels = registry.loc[registry["dataset"].eq(dataset)]
        if panels.empty or len(symbols) != len(genes):
            raise ValueError(f"Check the registry and gene axis for {dataset}")
        markers = set(panels["genes"].str.split(";").explode())
        duplicates = pd.Series(symbols).value_counts()
        details["registry_unique_symbols"] = len(markers)
        details["registry_missing_symbols"] = sorted(markers - set(symbols))
        details["registry_ambiguous_symbols"] = sorted(markers & set(duplicates[duplicates.gt(1)].index))
        if dataset == "wessels":
            tail = set(symbols[details["features_before_engineered_block"]:])
            details["panels_with_technical_features"] = [
                {"family": row.family, "program": row.program, "usable": bool(row.usable)}
                for row in panels.itertuples() if set(row.genes.split(";")) & tail
            ]
        if dataset != "norman":
            columns = ["target_a", "target_b", "n_cells", "single_a_cells", "single_b_cells",
                       "eligible", "exclusion_reason"]
            external_pairs.append(pairs[columns].assign(dataset=dataset))
        eligible = pairs.loc[pairs.eligible]
        summaries.append({
            "dataset": dataset, "cells_in_file": len(totals), "features_in_file": len(genes),
            "control_cells_before_reference_selection": controls, "single_conditions": len(singles),
            "single_conditions_ge30": int(singles.ge(30).sum()), "pair_conditions": len(pairs),
            "pair_conditions_ge30": int(pairs.n_cells.ge(30).sum()),
            "pairs_with_both_singles": int((pairs.single_a_cells.gt(0) & pairs.single_b_cells.gt(0)).sum()),
            "pairs_ge30_each": len(eligible),
            "parents_in_eligible_pairs": len(set(eligible.target_a) | set(eligible.target_b)),
        })
        receipt["cohorts"][dataset] = details
    args.output_dir.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=args.output_dir) as scratch:
        stage = Path(scratch)
        pd.DataFrame(summaries).to_csv(stage / "summary.csv", index=False)
        pd.concat(external_pairs).set_index("dataset").to_csv(stage / "external-pair-support.csv")
        receipt["output_sha256"] = {path.name: hashlib.sha256(path.read_bytes()).hexdigest()
                                    for path in sorted(stage.glob("*.csv"))}
        (stage / "manifest.json").write_text(json.dumps(receipt, indent=2) + "\n")
        for filename in ("summary.csv", "external-pair-support.csv", "manifest.json"):
            (stage / filename).replace(args.output_dir / filename)
    print((args.output_dir / "summary.csv").resolve())


if __name__ == "__main__":
    cohort_audit_cli()
