import numpy as np
import pandas as pd

from .pair_errors import MODELS


def rank_metrics(pair_rows, counts):
    """Estimate family MAE, paired gains and uncertainty, keeping own-panel tasks separate."""
    records = []
    for (dataset, evaluation, task), sample in pair_rows.groupby(["dataset", "evaluation", "task"]):
        keys = ["target_a", "target_b"]
        if task == "common":
            anchor = sample.loc[sample.family.eq("anchor_only")].set_index(keys).sort_index()
            if anchor.empty:
                raise ValueError("An anchor-only comparator is required for the common task.")
        n = len(sample[keys].drop_duplicates())
        rng = np.random.default_rng(4480)
        draws = rng.integers(0, n, size=(4000, n))
        for family, block in sample.groupby("family", sort=True):
            block = block.set_index(keys).sort_index()
            if len(block) != n or (task == "common" and not block.index.equals(anchor.index)):
                raise ValueError(f"Unpaired family comparison for {dataset} {family}.")
            record = dict(dataset=dataset, evaluation=evaluation, task=task, family=family,
                          n_pairs=n, n_endpoints=int(block.n_endpoints.iloc[0]))
            for model in MODELS:
                record[model + "_mae"] = block[model].mean()
                if model == "addition":
                    continue
                contrasts = {"gain_over_addition": block.addition - block[model]}
                if task == "common":
                    contrasts["gain_over_anchor_only"] = anchor[model] - block[model]
                if model == "ensemble":
                    contrasts["penalty_gain"] = block.ordinary_ensemble - block.ensemble
                for kind, delta in contrasts.items():
                    label = f"{model}_{kind}"
                    record[label] = delta.mean()
                    lo, hi = np.percentile(delta.to_numpy()[draws].mean(axis=1), [2.5, 97.5])
                    record[label + "_lo"] = lo
                    record[label + "_hi"] = hi
            records.append(record)
    summary = pd.DataFrame(records).merge(counts, on=["dataset", "family"], how="left", validate="many_to_one")
    is_common_family = summary.task.eq("common") & summary.family.ne("anchor_only")
    groups = summary.loc[is_common_family].groupby(["dataset", "evaluation"])
    summary["ensemble_rank"] = groups.ensemble_mae.rank(method="min").astype("Int64")
    return summary.sort_values(["dataset", "evaluation", "task", "ensemble_rank", "family"]).reset_index(drop=True)
