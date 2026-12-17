"""Measure detection and abundance in the frozen S-control pools for both screens."""

import argparse
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

from ..shared_programs.screen_sources import screen_sources
from ..shared_programs.selected_marker_counts import selected_marker_counts

FILES = {"norman": "norman_2019_raw.h5ad", "wessels": "WesselsSatija2023.h5ad"}
GEO = Path.home() / "Library/Caches/cdse/GSE213957_THP1-CaRPool-seq_and_GSE213957_HEX293FTstabRNA.tar.gz"


def control_genes(root, archive):
    """Join one-to-one endogenous genes by stable ID and apply the shared S-control gate."""
    frames = []
    excluded_ids, excluded_symbols = set(), set()
    for screen, filename in FILES.items():
        with h5py.File(root / "data/h5ad" / filename, "r") as h5:
            cells, axis, targets = screen_sources(root, screen, h5, archive)
            selected = cells.loc[cells.condition_role.eq("S_control")]
            cells, counts, unique, _ = selected_marker_counts(h5["X"], selected, axis, set(axis.gene))
        excluded_symbols.update(targets)
        excluded_ids.update(axis.loc[axis.gene.isin(targets), "feature_id"])
        frame = unique.rename(columns={"feature_id": "stable_gene_id", "gene": screen + "_symbol"})
        frame[screen + "_detection_fraction"] = counts.getnnz(axis=0) / len(cells)
        frame[screen + "_control_cpm"] = 1e6 * np.asarray(counts.sum(axis=0)).ravel() / cells.library_umis.sum()
        frames.append(frame)
    rows = frames[0].merge(frames[1], on="stable_gene_id", how="inner", validate="one_to_one")
    rows["perturbation_target"] = (rows.stable_gene_id.isin(excluded_ids)
                                   | rows.norman_symbol.isin(excluded_symbols)
                                   | rows.wessels_symbol.isin(excluded_symbols))
    rows["eligible"] = (~rows.perturbation_target & rows.stable_gene_id.str.fullmatch(r"ENSG\d+")
                        & rows.filter(like="_detection_fraction").ge(.05).all(axis=1)
                        & rows.filter(like="_control_cpm").ge(1).all(axis=1))
    return rows.sort_values("stable_gene_id", ignore_index=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--archive", type=Path, default=GEO)
    args = parser.parse_args()
    folder = args.root / "results/family_inputs"
    folder.mkdir(parents=True, exist_ok=True)
    frame = control_genes(args.root, args.archive)
    frame.to_csv(folder / "control-genes.csv", index=False, float_format="%.17g")
    print(f"Eligible shared genes: {frame.eligible.sum()} / {len(frame)}")
