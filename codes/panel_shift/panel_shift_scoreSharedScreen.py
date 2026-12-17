import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from ..panel_registry_repeatability import panel_registry_repeatability
from ..panel_registry_shifts import panel_registry_shifts


def score_shared_screen(root, name, screen, panels, stage):
    """Score full and split-half single-target responses on identical frozen marker lists."""
    cells, counts, mapped, digest = screen
    passing = panels.loc[panels.eligible_for_scoring]
    symbols = sorted(set(passing.eligible_markers.str.split("|", regex=False).explode()))
    positions = pd.Index(mapped.gene).get_indexer(symbols)
    if min(positions) < 0:
        raise ValueError(f"{name} is missing a retained marker.")
    genes = pd.Index(symbols)
    targets, effect = panel_registry_shifts(cells, counts[:, positions], genes)
    if len(targets) != {"norman": 105, "wessels": 26}[name]:
        raise ValueError(f"Unexpected target count for {name}.")
    window = cells.loc[cells.condition_role.eq("single")].groupby("condition")
    support = window.agg(n_cells=("barcode", "size"), total_library_umis=("library_umis", "sum"),
                         n_lanes=("gemgroup", "nunique")).rename_axis("target")
    if not targets.equals(support.index) or support.n_cells.min() < 30:
        raise ValueError("Missing or under-supported target.")
    control = cells.loc[cells.condition_role.eq("S_control")]
    matrix = pd.DataFrame(index=targets, columns=panels.program_id, dtype=float)
    qc_rows, half_frames = [], []
    for p in panels.itertuples():
        row = {"dataset": name, "program_id": p.program_id, "n_markers": p.n_eligible,
               "eligible_for_scoring": p.eligible_for_scoring}
        qc_rows.append(row)
        if not p.eligible_for_scoring:
            continue
        col = genes.get_indexer(p.eligible_markers.split("|"))
        if min(col) < 0 or len(col) != p.n_eligible or len(set(col)) != len(col):
            raise ValueError(f"Invalid finalized markers for {p.program_id}.")
        full = effect[:, :, col].mean(axis=2)
        if not np.isfinite(full).all():
            raise ValueError(f"Nonfinite response in {name}/{p.program_id}.")
        matrix[p.program_id] = full[0]
        rho = panel_registry_repeatability(full)
        halves = full[1:].reshape((10, 2, len(targets)))
        removed = (len(col) * full[0, :, None] - effect[0][:, col]) / (len(col) - 1)
        drop_rho = [spearmanr(full[0], marker_drop).statistic for marker_drop in removed.T]
        worst = int(np.nanargmin(drop_rho))
        row.update({"median_half_rho": np.median(rho), "minimum_half_rho": rho.min(), "maximum_half_rho": rho.max(),
                    "minimum_omit_one_rho": drop_rho[worst], "most_influential_omission": symbols[col[worst]],
                    "median_absolute_shift": np.median(np.abs(full[0]))})
        half_frames.append(pd.DataFrame({"program_id": p.program_id, "seed": np.repeat(range(4500,4510),len(targets)),
                                         "target": np.tile(targets, 10), "score_a": halves[:,0,:].ravel(),
                                         "score_b": halves[:,1,:].ravel()}))
    qc = pd.DataFrame(qc_rows)
    halves = pd.concat(half_frames, ignore_index=True)
    anchors = ["g1s_replication", "glycolytic_enzymes"]
    if name == "norman":
        base = pd.read_csv(root / "results/single_responses/responses.csv").pivot(index="target", columns="panel_id", values="score")
        np.testing.assert_allclose(matrix[anchors].loc[base.index], base[anchors], atol=1e-10, rtol=0)
        expected = pd.read_csv(root / "results/single_responses/half-scores.csv").rename(columns={"panel_id":"program_id"})
        actual = halves.loc[halves.program_id.isin(anchors)].set_index(["program_id","seed","target"]).sort_index()
        values = ["score_a","score_b"]
        expected = expected.set_index(["program_id","seed","target"]).loc[actual.index, values]
        np.testing.assert_allclose(actual[values], expected, atol=1e-10, rtol=0)
        check = "210 whole and 4,200 half scores reproduce the archived G1/S and glycolysis anchor outputs."
    else:
        summary = pd.read_csv(root / "results/wessels_singles/panel-qc.csv").query("family == 'A_manual'").set_index("program")
        ref_columns = ["median_cell_half_rho", "min_cell_half_rho", "max_cell_half_rho", "median_absolute_shift"]
        columns = ["median_half_rho", "minimum_half_rho", "maximum_half_rho", "median_absolute_shift"]
        np.testing.assert_allclose(qc.set_index("program_id").loc[anchors,columns], summary.loc[anchors,ref_columns],
                                   atol=1e-10, rtol=0)
        check = "Eight previously archived summary statistics reproduce for G1/S and glycolysis."
    compression = {"method": "gzip", "mtime": 0}
    matrix.to_csv(stage / f"{name}-single-scores.csv", float_format="%.15g")
    pd.DataFrame(effect[0], index=targets, columns=genes).to_csv(
        stage / f"{name}-marker-shifts.csv.gz", compression=compression, float_format="%.15g")
    halves.to_csv(stage / f"{name}-half-scores.csv.gz", index=False, compression=compression, float_format="%.15g")
    support.to_csv(stage / f"{name}-target-support.csv")
    evidence = {"single_cells": len(cells)-len(control), "target_conditions": len(targets), "s_controls": len(control),
                "s_controls_by_lane": {str(k): int(v) for k,v in control.gemgroup.value_counts().sort_index().items()},
                "selected_input_sha256": digest, "anchor_check": check}
    return qc, evidence
