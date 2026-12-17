"""Rebuild the two control-NMF panel libraries on frozen S cells and test half-sample stability."""

import argparse
from hashlib import sha256
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy import sparse

from .control_genes import FILES, GEO
from .fit_control_factors import fit_control_factors
from .match_control_factors import match_control_factors
from ..shared_programs.screen_sources import screen_sources
from ..shared_programs.selected_marker_counts import selected_marker_counts


def refit_control_nmf(root, archive, output):
    """Measure only S controls, fit full and lane-balanced half factors, and export their markers."""
    qc = pd.read_csv(root / "results/family_inputs/control-genes.csv").query("eligible")
    panels, stability = [], []
    for dataset, filename in FILES.items():
        symbols = qc.set_index("stable_gene_id")[dataset + "_symbol"]
        with h5py.File(root / "data/h5ad" / filename, "r") as handle:
            roster, axis, _ = screen_sources(root, dataset, handle, archive)
            controls = roster.loc[roster.condition_role.eq("S_control")]
            cells, counts, measured, _ = selected_marker_counts(handle["X"], controls, axis, set(symbols))
        pos = pd.Index(measured.feature_id).get_indexer(symbols.index)
        if (pos < 0).any() or len(cells) != {"norman": 2425, "wessels": 142}[dataset]:
            raise ValueError("Control NMF input differs from the shared S-only gene or cell universe.")
        log_cpm = (sparse.diags(1.e6 / cells.library_umis.to_numpy()) @ counts[:, pos]).tocsr()
        log_cpm.data = np.log1p(log_cpm.data)
        full, n_full = fit_control_factors(log_cpm, np.arange(len(cells)), 4480)
        for i, factor in enumerate(full):
            top = np.argsort(-factor, kind="stable")[:25]
            panels.append((dataset, "D_nmf", f"NMF{i+1}", ";".join(symbols.iloc[top])))
        shuffled = cells.assign(key=cells.barcode.map(lambda x: sha256(("4480|" + x).encode()).hexdigest()))
        lanes = shuffled.sort_values(["gemgroup", "key"]).groupby("gemgroup").cumcount().reindex(cells.index)
        a, b = np.flatnonzero(lanes.to_numpy() % 2 == 0), np.flatnonzero(lanes.to_numpy() % 2 == 1)
        first, n_a = fit_control_factors(log_cpm, a, 4480)
        second, n_b = fit_control_factors(log_cpm, b, 4480)
        for i, j, cosine, overlap in match_control_factors(first, second):
            stability.append((dataset, len(cells), len(a), len(b), n_full, n_a, n_b, i, j, cosine, overlap))
    output.mkdir(exist_ok=True, parents=True)
    pd.DataFrame(panels, columns=["dataset", "family", "program", "genes"]).to_csv(
        output / "s-control-nmf.csv", index=False)
    pd.DataFrame(stability, columns=["dataset", "n_s_controls", "n_half_a", "n_half_b", "full_iterations",
                 "half_a_iterations", "half_b_iterations", "half_a_factor", "matched_half_b_factor",
                 "loading_cosine", "top25_shared"]).to_csv(output / "s-control-nmf-stability.csv", index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--archive", type=Path, default=GEO)
    parser.add_argument("--output-dir", type=Path)
    args = parser.parse_args()
    refit_control_nmf(args.root, args.archive, args.output_dir or args.root / "results/family_inputs/source")
