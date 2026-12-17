import pandas as pd

from ..program_repeatability.review_inputs import CUTOFFS, RESIDUALS
from .confirm_responses import confirm_responses
from .response_direction import response_direction


def comparative_ranks(full, halves, orders, norman):
    """Rank repeated Wessels responses using its own fold-specific effect sizes and retain every Norman program."""
    key = ["pair_id", "program_id", "development_fold"]
    folds = []
    for fold in sorted(full.development_fold.unique()):
        train = full.loc[full.development_fold.ne(fold)]
        quantiles = train[RESIDUALS].abs().groupby(train.program_id).quantile(.9).set_axis(CUTOFFS, axis=1)
        folds.append(quantiles.assign(n_train_pairs=train.groupby("program_id").size(), development_fold=fold).reset_index())
    cutoffs = pd.concat(folds, ignore_index=True)
    decisions = response_direction(full, cutoffs).rename(columns={"direction": "full_direction"})
    candidates = decisions.loc[decisions.full_direction.ne("ordinary")]
    calls = confirm_responses(halves, cutoffs, candidates, ["seed"])
    order_calls = confirm_responses(orders, cutoffs, candidates, ["assignment"])
    anchor = calls.loc[calls.seed.eq(4500), [*key, "direction_a", "direction_b", "confirmed"]]
    support = calls.groupby(key).confirmed.sum().rename("supporting_splits")
    eligible_order = set(orders.pair_id)
    order = order_calls.pivot(index=key, columns="assignment", values="confirmed")
    order = order.reindex(columns=["primary", "swapped"]).rename(columns=lambda s: "order_" + s)
    decisions = decisions.join(anchor.set_index(key), on=key).join(support, on=key).join(order, on=key)
    decisions["order_eligible"] = decisions.pair_id.isin(eligible_order)
    decisions["candidate"] = decisions.full_direction.ne("ordinary")
    decisions["confirmed"] = decisions.confirmed.eq(True)
    decisions["supporting_splits"] = decisions.supporting_splits.fillna(0).astype(int)
    decisions["stable_8_of_10"] = decisions.supporting_splits.ge(8)
    decisions["confirmed_above"] = decisions.confirmed & decisions.full_direction.eq("above")
    decisions["confirmed_below"] = decisions.confirmed & decisions.full_direction.eq("below")
    for col in ["order_primary", "order_swapped"]:
        decisions[col] = decisions[col].eq(True).astype("boolean").where(decisions.order_eligible)
    summary = decisions.groupby("program_id").agg(
        wessels_eligible_pairs=("pair_id", "nunique"), wessels_candidates=("candidate", "sum"),
        wessels_confirmed=("confirmed", "sum"), wessels_confirmed_above=("confirmed_above", "sum"),
        wessels_confirmed_below=("confirmed_below", "sum"), wessels_stable_8_of_10=("stable_8_of_10", "sum"))
    subset = decisions.loc[decisions.order_eligible].groupby("program_id")
    supplemental = subset.agg(order_eligible_pairs=("pair_id", "nunique"), order_candidates=("candidate", "sum"),
                              mixed86_confirmed=("confirmed", "sum"), order_confirmed=("order_primary", "sum"),
                              swapped_order_confirmed=("order_swapped", "sum"))
    summary = summary.join(supplemental)
    summary["wessels_prevalence"] = summary.wessels_confirmed / summary.wessels_eligible_pairs
    summary["wessels_rank"] = summary.wessels_prevalence.rank(method="min", ascending=False).astype(int)
    cols = ["rank", "eligible_pairs", "candidates", "confirmed", "confirmed_above", "confirmed_below", "prevalence"]
    benchmark = norman.set_index("program_id")[["endpoint_label", *cols]]
    comparison = benchmark.rename(columns={name: "norman_" + name for name in cols}).join(summary, validate="one_to_one")
    if len(summary) != len(benchmark) or comparison.wessels_rank.isna().any():
        raise ValueError("Both screens must contain the same programs.")
    comparison = comparison.reset_index().sort_values(["wessels_rank", "endpoint_label"], key=lambda col:
        col.str.casefold() if col.name == "endpoint_label" else col)
    return comparison, decisions, cutoffs
