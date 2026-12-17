import numpy as np
import pandas as pd

from .benchmark_evaluate import LABELS


def benchmark_ranking(scores, by_seed=False):
    """Rank mean per-condition distances and signed correlations in the original evaluation population."""
    groups = ["seed"] if by_seed else []
    table = scores.groupby(groups + ["method"], as_index=False).agg(
        n_rows=("perturbation", "size"), n_unique_pairs=("perturbation", "nunique"),
        l2=("l2", "mean"), pearson_delta=("pearson_delta", "mean"))
    table["source"] = np.where(table.method.eq("cdse_ridge"), "local adaptation", "published")
    table["label"] = table.method.map(LABELS)
    roster = table.groupby("seed") if by_seed else table
    table["l2_rank"] = roster["l2"].rank(method="min").astype(int)
    table["pearson_rank"] = roster["pearson_delta"].rank(method="min", ascending=False).astype("Int64")
    columns = groups + ["method", "label", "source", "n_rows", "n_unique_pairs", "l2", "l2_rank",
                        "pearson_delta", "pearson_rank"]
    return table[columns].sort_values(groups + ["l2_rank"]).reset_index(drop=True)
