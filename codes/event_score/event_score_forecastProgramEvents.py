from pathlib import Path

import numpy as np
import pandas as pd

from .fit_event_fold import MODELS, fit_event_fold


def forecast_program_events(root, screen):
    """Issue untouched pair forecasts, then apply training cutoffs to the held-out RNA responses."""
    if screen not in ("Norman", "Wessels"):
        raise ValueError("Expected the Norman or Wessels development cohort.")
    with np.load(Path(root) / f"results/family_inputs/{screen.lower()}.npz", allow_pickle=False) as data:
        targets, a, b, folds, panels, singles, doubles = [data[k] for k in
                ("targets", "target_a", "target_b", "folds", "anchor_ids", "full_anchor", "dev_anchor")]
    pairs = pd.DataFrame({"target_a": a, "target_b": b, "fold": folds})
    pairs["pair_id"] = pairs.target_a + "+" + pairs.target_b
    expected = 104 if screen == "Norman" else 136
    if (len(pairs) != expected or not pairs.pair_id.is_unique or len(targets) != len(set(targets))
            or not (a < b).all() or set(folds) != {1, 2, 3, 4, 5} or len(set(panels)) != 32):
        raise ValueError("Unexpected pair, program or fold inventory.")
    targets = pd.Index(targets)
    parents = np.column_stack([targets.get_indexer(a), targets.get_indexer(b)])
    if parents.min() < 0:
        raise ValueError("Missing measured parent single.")
    tables, thresholds = [], []
    for fold in range(1, 6):
        test = folds == fold
        cutoff, scores, signs, estimates = fit_event_fold(singles, parents[~test], doubles[~test], parents[test])
        additive = singles[parents[test]].sum(axis=1)
        delta = doubles[test] - additive
        n, p = delta.shape
        thresholds.append(pd.DataFrame({"screen": screen, "fold": fold, "program": panels, "cutoff": cutoff,
                                        "n_train_pairs": int((~test).sum()), "n_test_pairs": n}))
        table = pairs.loc[test].loc[pairs.index[test].repeat(p)].reset_index(drop=True)
        table.insert(0, "screen", screen)
        table["program"] = np.tile(panels, n)
        table["addition"] = additive.ravel()
        table["observed"] = doubles[test].ravel()
        table["residual"] = delta.ravel()
        table["cutoff"] = np.tile(cutoff, n)
        table["event_direction"] = (np.sign(delta) * (np.abs(delta) > cutoff)).astype(int).ravel()
        budget = (len(table) + 9) // 10
        for name in MODELS:
            table[name + "_score"] = scores[name].ravel()
            table[name + "_sign"] = signs[name].ravel()
            order = table.sort_values([name + "_score", "pair_id", "program"], ascending=[False, True, True])
            table[name + "_call"] = table.index.isin(order.index[:budget])
            if name in estimates:
                table[name + "_residual"] = estimates[name].ravel()
        tables.append(table)
    return pd.concat(tables, ignore_index=True), pd.concat(thresholds, ignore_index=True)
