import numpy as np

from ..program_repeatability.review_inputs import MODELS


def align_orders(pairs, ordered):
    """Label the first guide target and count positive measurements without changing the canonical assignments."""
    orders = ordered.copy()
    orders["partner"] = orders.pair_id.map(pairs.set_index("pair_id").partner)
    med24_first = orders.construct.eq("MED24_g1:" + orders.partner + "_g2")
    partner_first = orders.construct.eq(orders.partner + "_g1:MED24_g2")
    if not (med24_first ^ partner_first).all():
        raise ValueError("Each ordered measurement must map to exactly one MED24 guide position.")
    orders["order_label"] = np.where(med24_first, "MED24 first", "Partner first")
    one_is_med24 = pairs.order_1_construct.eq("MED24_g1:" + pairs.partner + "_g2")
    for field in ["cells", "views_above", "views_below"]:
        first, second = pairs[f"order_1_{field}"], pairs[f"order_2_{field}"]
        pairs[f"med24_first_{field}"] = first.where(one_is_med24, second)
        pairs[f"partner_first_{field}"] = second.where(one_is_med24, first)
    ratios = orders[[mode + "_ratio" for mode in MODELS]]
    above_zero = ratios.gt(0).sum(axis=1).groupby(orders.pair_id).sum()
    pairs["order_measurements_above_zero_of_16"] = pairs.pair_id.map(above_zero).astype("Int64")
    pairs["pooled_log_departure"] = pairs.pooled_observed_log - pairs.pooled_log_null_log
    pairs["pooled_log_above_addition"] = pairs.pooled_log_departure.gt(0).astype("boolean").where(pairs.pooled_eligible)
    pairs["pooled_log_smaller_decline"] = pairs.pooled_observed_log.lt(0) & pairs.pooled_log_above_addition
    pairs["pooled_log_smaller_decline"] = pairs.pooled_log_smaller_decline.where(pairs.pooled_eligible)
    return pairs, orders.sort_values(["partner", "order_label", "parent_half"]).reset_index(drop=True)
