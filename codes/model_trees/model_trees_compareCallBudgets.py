"""Compare event rankings at the calibrated sum's call count within each held fold and direction."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd


def compare_call_budgets(results):
    """Rank each method's signed departures relative to the cutoff and score equal-length lists."""
    keys = ["role", "development_fold", "pair_id", "program_id"]
    predictions = pd.read_csv(results / "oof-predictions.csv", float_precision="round_trip")
    events = pd.read_csv(results / "event-labels.csv", float_precision="round_trip")
    data = predictions.merge(events[keys + ["cutoff", "calibrated_direction", "observed_direction"]],
                             on=keys, validate="one_to_one", how="outer", indicator=True)
    if not data._merge.eq("both").all() or not data.cutoff.gt(0).all():
        raise ValueError("Each held prediction requires a matching event label and positive cutoff.")
    records = []
    for (role, fold), group in data.groupby(["role", "development_fold"]):
        for direction, sign in [("above", 1), ("below", -1)]:
            budget = int(group.calibrated_direction.eq(direction).sum())
            for model in ["calibrated", "nonlinear"]:
                strength = sign * (group[model] - group.addition) / group.cutoff
                ranked = group.assign(strength=strength).sort_values(
                    ["strength", "pair_id", "program_id"], ascending=[False, True, True])
                chosen = ranked.head(budget)
                if model == "calibrated" and not chosen.calibrated_direction.eq(direction).all():
                    raise ValueError("The equal-budget calibrated list differs from its threshold calls.")
                hits = int(chosen.observed_direction.eq(direction).sum())
                records.append({"role": role, "development_fold": fold, "direction": direction,
                                "model": model, "calls": budget, "correct": hits, "false": budget - hits,
                                "observed": int(group.observed_direction.eq(direction).sum()),
                                "tied_at_boundary": bool(0 < budget < len(ranked) and
                                    np.isclose(ranked.strength.iloc[budget], ranked.strength.iloc[budget-1],
                                               rtol=0, atol=0))})
    return pd.DataFrame(records)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results-dir", type=Path, default=Path("results/program_nonlinear"))
    directory = parser.parse_args().results_dir
    compare_call_budgets(directory).to_csv(directory / "equal-call-recovery.csv", index=False)
