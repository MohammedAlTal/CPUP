import argparse
import json
from pathlib import Path

import pandas as pd

from .condition_inventory import condition_inventory
from .file_digest import file_digest
from .geo_samples import geo_samples
from .lower_order_support import lower_order_support
from .marker_axis import marker_axis
from .materialize_archive import materialize_archive
from .plot_condition_support import plot_condition_support
from .metadata_only import metadata_only
from .source_download import source_download

SERIES = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE217nnn/GSE217066"
SOFT = "GSE217066_family.soft.gz"
ARCHIVE = "GSE217066_210715_combinatorial.h5ad.gz"
EXPECTED_SOFT = "124d2edc2e6b933ad14ed9b579993c88391930177883f11eb9e39f7b39858bdc"
EXPECTED_ARCHIVE = "6008ac8a187e1a20b386a33d3b5c75d0cb0f8f00908bf6b5306bf40a7372c8c0"
EXPECTED_H5 = "69e6f63cf3e6cbe0fb6c8991617001c077269898c47f7ec2d9c8320110cfd02c"


def metadata_cli() -> None:
    """Verify source artifacts and export design support, control feasibility and marker-axis coverage."""
    parser = argparse.ArgumentParser(description="Audit Joung sample, perturbation and reference metadata.")
    parser.add_argument("--cache", type=Path, required=True, help="External cache for the GEO inputs")
    parser.add_argument("--panels", type=Path, default=Path("results/shared_program_definitions/panel-review.csv"))
    parser.add_argument("--output", type=Path, default=Path("results/joung_metadata"))
    parser.add_argument("--minimum-cells", type=int, default=30)
    args = parser.parse_args()
    if args.minimum_cells < 1:
        parser.error("--minimum-cells must be positive")
    soft = source_download(f"{SERIES}/soft/{SOFT}", args.cache / SOFT, EXPECTED_SOFT)
    source = args.cache / ARCHIVE.removesuffix(".gz")
    if not source.is_file():
        archive = source_download(f"{SERIES}/suppl/{ARCHIVE}", args.cache / ARCHIVE, EXPECTED_ARCHIVE)
        source = materialize_archive(archive)
    if file_digest(source) != EXPECTED_H5:
        raise ValueError("Unexpected H5AD artifact digest")
    samples = geo_samples(soft)
    design, axes, selection = metadata_only(source)
    conditions = condition_inventory(design["TF"])
    support = lower_order_support(conditions, args.minimum_cells)
    targets = {orf.split("-", maxsplit=1)[-1] for row in conditions.target_key if row for orf in row.split("|")}
    reviews = pd.read_csv(args.panels)
    coverage = pd.concat([
        marker_axis(reviews, symbols, targets).assign(feature_axis=axis)
        for axis, symbols in axes.items()
    ], ignore_index=True)
    results = {
        "geo-samples.csv": samples,
        "condition-counts.csv": conditions,
        "lower-order-support.csv": support,
        "marker-axis.csv": coverage,
    }
    stratum_columns = list(design.columns.drop("TF"))
    if stratum_columns:
        strata = design.groupby(["TF", *stratum_columns], observed=True, dropna=False).size()
        results["condition-strata.csv"] = strata.rename("cells").reset_index()
    args.output.mkdir(exist_ok=True, parents=True)
    for name, table in results.items():
        table.to_csv(args.output / name, index=False)
    plot_condition_support(conditions, args.output)
    manifest = {
        "accession": "GSE217066", "publication": "https://doi.org/10.1016/j.cell.2022.11.026",
        "sources": {
            SOFT: {"url": f"{SERIES}/soft/{SOFT}", "sha256": EXPECTED_SOFT},
            ARCHIVE: {"url": f"{SERIES}/suppl/{ARCHIVE}", "sha256": EXPECTED_ARCHIVE,
                      "decompressed_sha256": EXPECTED_H5},
        },
        "read_boundary": "Full compressed file transported as opaque bytes. Numerical expression, RNA QC, embeddings and cluster assignments were not accessed as data.",
        "hdf5_metadata": selection,
        "panel_definition_sha256": file_digest(args.panels),
        "observation_rows": len(design),
        "feature_axis_lengths": {axis: len(symbols) for axis, symbols in axes.items()},
        "unique_identifiers_by_axis": {axis: len(set(symbols)) for axis, symbols in axes.items()},
        "minimum_cells": args.minimum_cells,
        "pooled_counts_only": True,
        "output_sha256": {name: file_digest(args.output / name) for name in sorted(results)},
    }
    (args.output / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")


if __name__ == "__main__":
    metadata_cli()
