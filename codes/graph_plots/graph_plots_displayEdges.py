def display_edges(consensus, group_map):
    """Choose up to fourteen stable edges per screen, with at most two per pair of biological groups."""
    ordered = consensus.loc[consensus.n_folds.ge(4)].sort_values(
        ["dataset", "n_folds", "mean_abs_weight", "source", "target"],
        ascending=[True, False, False, True, True], kind="stable").copy()
    ordered["group_pair"] = [tuple(sorted((group_map[a], group_map[b])))
                             for a, b in zip(ordered.source, ordered.target)]
    allowed = ordered.groupby(["dataset", "group_pair"], sort=False).head(2)
    return allowed.groupby("dataset", sort=False).head(14).drop(columns="group_pair")
