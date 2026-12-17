import argparse
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

from .assign_arms import ARMS, TREATMENTS, assign_arms
from .primary_markers import primary_markers

PREFIX = "GSM2406677_10X005_"
BASE = "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM2406nnn/GSM2406677/suppl/"
SIZES = {"barcodes.tsv.gz": 58348, "cell_identities.csv.gz": 184186,
         "genes.tsv.gz": 257091, "matrix.mtx.txt.gz": 199715348}

DIGESTS = {'barcodes.tsv.gz': '0525bc03ebd7ba7c0b7a777ff9a739330fdaa092568363c9e0e7b85ebce15895',
           'cell_identities.csv.gz': 'fc9cb6314594345057c1b937fa0c7947399f073196a3104963da609be7b74d14',
           'genes.tsv.gz': 'a804084f5c41b55746aea5c932935937f0580aa375b205ecd75f445cb54fd5ad',
           'matrix.mtx.txt.gz': '36392a38e727e5cf3c4c2eff4b0d19f4b16009926aabcc80d002256345c714b4'}


def pool_counts(root, cache, output):
    """Pool GEO coordinates into marker counts and whole-library totals for each arm and half."""
    paths = {name: cache / (PREFIX + name) for name in SIZES}
    hashes = {}
    for name, path in paths.items():
        if path.stat().st_size != SIZES[name]:
            raise ValueError(f"Unexpected size compared with the GEO file list: {path.name}")
        with path.open("rb") as handle:
            hashes[path.name] = hashlib.file_digest(handle, "sha256").hexdigest()
        if hashes[path.name] != DIGESTS[name]:
            raise ValueError(f"Compressed file hash differs from the reviewed GEO input: {path.name}")
    groups, support = assign_arms(paths["barcodes.tsv.gz"], paths["cell_identities.csv.gz"])
    genes = pd.read_csv(paths["genes.tsv.gz"], sep="\t", names=["stable_id", "symbol"])
    if genes.stable_id.duplicated().any() or not genes.stable_id.str.startswith("ENSG").all():
        raise ValueError("Expected unique endogenous feature IDs.")
    register = root / "results/shared_panel_freeze/markers.csv"
    slots = np.flatnonzero(genes.stable_id.isin(primary_markers(register).stable_gene_id))
    marker_number = np.full(len(genes), -1, dtype=int)
    marker_number[slots] = np.arange(len(slots))
    n_groups = len(TREATMENTS) * len(ARMS) * 2
    libraries = np.zeros(n_groups, dtype=np.int64)
    markers = np.zeros((n_groups, len(slots)), dtype=np.int64)
    total_entries = 0
    with gzip.open(paths["matrix.mtx.txt.gz"], "rt") as handle:
        if not handle.readline().lower().startswith("%%matrixmarket matrix coordinate"):
            raise ValueError("Unexpected Matrix Market header.")
        line = handle.readline()
        while line.startswith("%"):
            line = handle.readline()
        n_genes, n_barcodes, nnz = map(int, line.split())
        if (n_genes, n_barcodes) != (len(genes), len(groups)):
            raise ValueError("Matrix and label dimensions disagree.")
        for chunk in pd.read_csv(handle, sep=r"\s+", names=["row","col","umi"], dtype=np.int32, chunksize=500000):
            i, j, values = chunk.row.to_numpy() - 1, chunk.col.to_numpy() - 1, chunk.umi.to_numpy()
            if i.min() < 0 or j.min() < 0 or i.max() >= n_genes or j.max() >= n_barcodes or values.min() < 0:
                raise ValueError("Invalid RNA count or coordinate.")
            total_entries += len(chunk)
            group = groups[j]
            keep = group >= 0
            np.add.at(libraries, group[keep], values[keep])
            keep &= marker_number[i] >= 0
            np.add.at(markers, (group[keep], marker_number[i[keep]]), values[keep])
    if total_entries != nnz or (libraries <= 0).any() or (markers.sum(axis=1) > libraries).any():
        raise ValueError("Incomplete RNA matrix.")
    output.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(output / "arm-counts.npz", gene_ids=genes.stable_id.to_numpy(dtype=str)[slots],
                        counts=markers.reshape(3,8,2,-1), library=libraries.reshape(3,8,2),
                        treatments=np.array(TREATMENTS), arms=np.array(ARMS))
    support.to_csv(output / "arm-support.csv", index=False)
    receipt = {"source": BASE, "source_bytes": {PREFIX+k:v for k,v in SIZES.items()},
               "source_sha256_compressed": hashes, "marker_register_sha256": hashlib.sha256(register.read_bytes()).hexdigest(),
               "endpoint_register_sha256": hashlib.sha256(register.with_name("endpoints.csv").read_bytes()).hexdigest(),
               "n_gene_rows": n_genes, "n_cell_barcodes": n_barcodes, "n_nonzero_entries": nnz,
               "n_assigned_cells": int(support.cells.sum())}
    (output / "source.json").write_text(json.dumps(receipt, indent=2)+"\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=pool_counts.__doc__)
    p.add_argument("--root", type=Path, default=Path.cwd())
    p.add_argument("--cache", type=Path, required=True)
    p.add_argument("--output", type=Path, default=Path("results/adamson_triple"))
    args = p.parse_args()
    pool_counts(args.root, args.cache, args.output)
