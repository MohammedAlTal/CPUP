import argparse
import gzip
import hashlib
import io
import json
from pathlib import Path
import re
import tarfile

import h5py
import numpy as np
import pandas as pd
from scipy.io import mmread
from scipy.sparse import csr_matrix

from .cohort_audit_column import cohort_audit_column
from .cohort_audit_wessels_geo import cohort_audit_wessels_geo


def wessels_count_audit(source: Path, cache: Path, output: Path) -> dict:
    """Compare every local count with GEO and reconstruct the two published RNA fields per lane."""
    archive = cache / "GSE213957_THP1-CaRPool-seq_and_GSE213957_HEX293FTstabRNA.tar.gz"
    metadata = cache / "GSE213957_THP1-CaRPool-seq.metadata.tsv.gz"
    checksums = {}
    for path in (archive, metadata, source):
        with path.open("rb") as stream:
            checksums[path.name] = hashlib.file_digest(stream, "sha256").hexdigest()
    if checksums[archive.name] != "0e13c092c8128cd71406ce24c6d92a662651125cbbd886fd5af038eec86c199f":
        raise ValueError("Unexpected GSE213957 archive. Review the release before rerunning.")
    lanes = []
    with h5py.File(source) as handle, tarfile.open(archive, "r|gz") as package:
        annotations = cohort_audit_wessels_geo(handle, metadata)
        barcode = cohort_audit_column(handle, "obs/cell_barcode")
        lane = cohort_audit_column(handle, "obs/10X_lane")
        symbols = cohort_audit_column(handle, "var/gene_symbol")
        feature_totals = np.zeros(len(symbols), dtype=np.int64)
        matrix = handle["X"]
        ptr = matrix["indptr"][:]
        if matrix.attrs["encoding-type"] != "csr_matrix":
            raise ValueError("Expected a CSR matrix.")
        for member in package:
            match = re.search(r"\.GEXGDO([1234])\.(barcodes\.tsv|features\.tsv|matrix\.mtx)\.gz$", member.name)
            if not match:
                continue
            key, kind = "L" + match[1], match[2]
            with gzip.GzipFile(fileobj=package.extractfile(member)) as stream:
                if kind == "barcodes.tsv":
                    names = pd.read_csv(stream, header=None, sep="\t")[0].str.removesuffix("-1")
                    raw_barcodes = pd.Index(key + "_" + names)
                    continue
                if kind == "features.tsv":
                    features = pd.read_csv(stream, header=None, names=["id", "symbol", "type"], sep="\t")
                    if lanes and not features.equals(reference_features):
                        raise ValueError("GEO feature definitions changed between lanes.")
                    reference_features = features
                    duplicated = features.symbol.duplicated()
                    renamed = features.symbol.where(~duplicated, features.symbol + "-1")
                    if not np.array_equal(renamed, symbols):
                        raise ValueError("GEO and local feature symbols or order disagree.")
                    human = features.id.str.fullmatch(r"ENSG[0-9]+")
                    if (not np.array_equal(np.flatnonzero(human), np.arange(20631))
                            or not features.type.iloc[:20639].eq("Gene Expression").all()
                            or not features.type.iloc[20639:].eq("CRISPR Guide Capture").all()):
                        raise ValueError("Unexpected feature boundary in the GEO archive.")
                    continue
                raw = mmread(io.BytesIO(stream.read())).T.tocsr()
            if raw.shape != (len(raw_barcodes), len(features)) or not raw_barcodes.is_unique:
                raise ValueError("GEO matrix and axes disagree.")
            rows = np.flatnonzero(lane == key)
            take = raw_barcodes.get_indexer(barcode[rows])
            if (take < 0).any() or not np.all(np.diff(rows) == 1):
                raise ValueError("Missing GEO barcodes or unexpected local lane ordering.")
            retained = (raw.getnnz(axis=0) >= 3) & features.type.eq("Gene Expression").to_numpy()
            subset = raw[take]
            del raw
            start, end = rows[0], rows[-1] + 1
            block = slice(ptr[start], ptr[end])
            local = csr_matrix((matrix["data"][block], matrix["indices"][block],
                                ptr[start:end + 1] - ptr[start]), shape=subset.shape)
            if (subset != local).nnz:
                raise ValueError(f"Discordant GEO and H5AD count entries in {key}.")
            feature_totals += subset.sum(axis=0).A1
            del local
            filtered = subset[:, retained]
            counts = handle["obs/ncounts"][start:end]
            genes = handle["obs/ngenes"][start:end]
            if (not np.array_equal(filtered.sum(axis=1).A1, counts)
                    or not np.array_equal(filtered.getnnz(axis=1), genes)):
                raise ValueError(f"Unexplained RNA annotation differences in {key}.")
            expression = subset[:, :20639].sum(axis=1).A1
            endogenous = subset[:, :20631].sum(axis=1).A1
            lanes.append({
                "lane": key, "geo_barcodes": len(raw_barcodes), "matched_cells": len(rows),
                "matched_nonzero_counts": subset.nnz, "retained_features": int(retained.sum()),
                "endogenous_umis": int(endogenous.sum()), "engineered_umis": int((expression - endogenous).sum()),
                "guide_umis": int(subset.sum() - expression.sum()),
                "expression_umis_removed": int((expression - counts).sum()),
                "affected_cells": int((expression != counts).sum()), "published_umis": int(counts.sum()),
                "matched_ncounts": len(rows), "matched_ngenes": len(rows),
            })
            del filtered, subset
    if sorted(row["lane"] for row in lanes) != ["L1", "L2", "L3", "L4"]:
        raise ValueError("Expected four distinct lanes.")
    audit = pd.DataFrame(lanes)
    duplicates = reference_features[reference_features.symbol.duplicated(keep=False)].copy()
    duplicates["local_symbol"] = symbols[duplicates.index]
    duplicates["local_umis"] = feature_totals[duplicates.index]
    output.mkdir(exist_ok=True, parents=True)
    audit.to_csv(output / "lane-audit.csv", index=False)
    duplicates.to_csv(output / "duplicate-symbols.csv", index_label="zero_based_column")
    receipt = {
        "geo": "GSE213957", "input_sha256": checksums, "annotation_check": annotations,
        "feature_counts": {"human": 20631, "engineered": 8, "guide_capture": 413},
        "reconstruction": "Gene Expression detected in at least 3 GEO barcodes within each lane before cell selection",
        "cells_verified": int(audit.matched_cells.sum()),
        "nonzero_entries_verified": int(audit.matched_nonzero_counts.sum()),
        "unequal_count_entries": 0, "unequal_ncounts": 0, "unequal_ngenes": 0,
    }
    (output / "manifest.json").write_text(json.dumps(receipt, indent=2) + "\n")
    return receipt


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Reconcile Wessels H5AD counts with all four GEO lanes.")
    parser.add_argument("--source", type=Path, default=Path("data/h5ad/WesselsSatija2023.h5ad"))
    parser.add_argument("--cache", type=Path, default=Path.home() / "Library/Caches/cdse")
    parser.add_argument("--output", type=Path, default=Path("results/wessels_counts"))
    print(json.dumps(wessels_count_audit(**vars(parser.parse_args())), indent=2))
