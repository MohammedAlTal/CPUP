def summarize_pairs(inventory, pooled, mixed, ordered):
    """Count concordant views in each direction and distinguish failures from untested comparisons."""
    pairs = inventory.set_index("pair_id")
    fields = ["direction", "observed_log", "log_null_log", "linear_null_log", "observed_cpm",
              "log_null_cpm", "linear_null_cpm", "min_ratio", "max_ratio", "limiting_above", "limiting_below"]
    pairs = pairs.join(pooled.set_index("pair_id")[fields].add_prefix("pooled_"), validate="one_to_one")
    for direction in ["above", "below"]:
        mixed_match = mixed.direction.eq(direction).groupby([mixed.pair_id, mixed.seed]).all()
        pairs[f"mixed_splits_{direction}"] = mixed_match.groupby(level="pair_id").sum().astype("Int64")
        pairs[f"anchor_split_{direction}"] = mixed_match.xs(4500, level="seed").astype("boolean")
        pairs[f"mixed_stable_{direction}"] = pairs[f"mixed_splits_{direction}"].ge(8)
        views = ordered.direction.eq(direction)
        sums = views.groupby(ordered.pair_id).sum().astype("Int64")
        count = f"order_views_{direction}"
        pairs[count] = sums
        for order in [1, 2]:
            passed = views.loc[ordered.guide_order.eq(order)]
            pairs[f"order_{order}_views_{direction}"] = passed.groupby(ordered.pair_id).sum().astype("Int64")
        pairs[f"all_orders_{direction}"] = pairs[count].eq(4)
        pairs[f"strict_{direction}"] = (pairs[f"all_orders_{direction}"] & pairs.pooled_direction.eq(direction)
                                        ).where(pairs.order_eligible)
    pairs["order_min_ratio"] = ordered.groupby("pair_id").min_ratio.min()
    pairs["order_max_ratio"] = ordered.groupby("pair_id").max_ratio.max()
    return pairs.reset_index()
