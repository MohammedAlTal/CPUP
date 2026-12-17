import pandas as pd


def resolve_pair_support(root, guides, expected, audit):
    """Verify assayed pairs against cell counts, eligible parents and frozen Wessels fold assignments."""
    path = root / "results"
    pairs = guides.merge(audit.drop(columns="dataset"), on=["target_a", "target_b"], validate="one_to_one")
    eligible = pairs[["n_cells", "single_a_cells", "single_b_cells"]].min(axis=1).ge(30)
    if (set(pairs.pair_id) != expected or not eligible.equals(pairs.eligible)
            or not pairs.n_cells.eq(pairs.order_1_cells + pairs.order_2_cells).all()):
        raise ValueError("Pair coverage disagrees with the frozen Wessels inventory.")
    pairs = pairs.rename(columns={"eligible": "pooled_eligible"})
    pairs["order_eligible"] = pairs.pooled_eligible & pairs[["order_1_cells", "order_2_cells"]].min(axis=1).ge(30)
    pairs.loc[pairs.pooled_eligible & ~pairs.order_eligible, "exclusion_reason"] = (
        "Fewer than 30 double cells in one physical guide order")
    frozen = pd.read_csv(path / "knockdown_replication/pair-support.csv")
    eligible_pairs = pairs.loc[pairs.pooled_eligible].set_index("pair_id").sort_index()
    cols = ["target_a", "target_b", "n_cells", "single_a_cells", "single_b_cells", "order_1_cells", "order_2_cells"]
    supported = frozen.loc[frozen.pair_id.isin(expected)].set_index("pair_id").sort_index()
    pd.testing.assert_frame_equal(eligible_pairs[cols], supported[cols])
    pairs = pairs.join(supported.development_fold, on="pair_id", validate="one_to_one")
    pairs["development_fold"] = pairs.development_fold.astype("Int64")
    return pairs.sort_values("pair_id").reset_index(drop=True)
