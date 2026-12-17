import numpy as np
import pandas as pd

from ..program_repeatability.review_inputs import RESIDUALS


def crossed_replication(samples, links, design):
    """Compute both crossed Spearman correlations for each frozen link and own-program agreement."""
    programs = pd.Index(sorted(samples.program_id.unique()))
    pair_index = pd.Index(sorted(samples.pair_id.unique()))
    first = programs.get_indexer(links.program_a)
    second = programs.get_indexer(links.program_b)
    if (first < 0).any() or (second < 0).any():
        raise ValueError("A frozen link includes a missing program.")
    rows, reliability = [], []
    for seed, sample in samples.groupby("seed", sort=True):
        values = sample.pivot(index="pair_id", columns=["half", "program_id"], values=RESIDUALS)
        for readout in RESIDUALS:
            matrices = []
            for half in ["A", "B"]:
                data = values[readout][half].reindex(index=pair_index, columns=programs)
                if not np.isfinite(data.to_numpy()).all():
                    raise ValueError("Every pair and program must be present in both halves.")
                ranks = data.rank().to_numpy()
                ranks -= ranks.mean(axis=0)
                norm = np.linalg.norm(ranks, axis=0)
                matrices.append(np.divide(ranks, norm, out=np.full_like(ranks, np.nan), where=norm > 0))
            a, b = matrices
            ab = (a[:, first] * b[:, second]).sum(axis=0)
            ba = (a[:, second] * b[:, first]).sum(axis=0)
            rows.append(links[["program_a", "program_b"]].assign(
                design=design, seed=seed, readout=readout, n_pairs=len(pair_index), rho_ab=ab, rho_ba=ba))
            if readout == "log_on_log_residual":
                reliability.append(pd.DataFrame(
                    {"design": design, "seed": seed, "program_id": programs, "n_pairs": len(pair_index),
                     "self_rho": (a*b).sum(axis=0)}))
    return pd.concat(rows, ignore_index=True), pd.concat(reliability, ignore_index=True)
