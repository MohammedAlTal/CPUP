import numpy as np
import pandas as pd


def summarize_pair_targets(pairs: pd.DataFrame, single_counts: pd.Series) -> pd.DataFrame:
    """Count distinct pairs and retained double cells incident to each target in each partition."""
    targets = pd.Index(sorted(set(pairs["target_a"]) | set(pairs["target_b"]) | set(single_counts.index)),
                       name="target")
    summary = single_counts.reindex(targets, fill_value=0).rename("single_cells").to_frame()
    for split in ("development", "test"):
        selected = pairs.loc[pairs["split"].eq(split)]
        endpoints = selected.melt(id_vars="n_cells", value_vars=["target_a", "target_b"], value_name="target")
        by_target = endpoints.groupby("target")["n_cells"]
        summary[f"{split}_pairs"] = by_target.size().reindex(targets, fill_value=0)
        summary[f"{split}_double_cells"] = by_target.sum().reindex(targets, fill_value=0)
        if summary[f"{split}_pairs"].sum() != 2 * len(selected):
            raise ValueError(f"Target incidence disagrees with the count of {split} pairs.")
    development = summary["development_pairs"].gt(0)
    test = summary["test_pairs"].gt(0)
    summary["set_membership"] = np.select(
        [development & test, development, test], ["both", "development_only", "test_only"], default="neither",
    )
    return summary.reset_index()
