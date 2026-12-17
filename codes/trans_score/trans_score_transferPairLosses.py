import pandas as pd

from ..cross_panel_review.endpoint_groups import endpoint_groups


def transfer_pair_losses(predictions):
    """Average scaled errors across the two disjoint cell views and hidden programs within each biological pair."""
    keys = ["scaling", "pair_id", "development_fold", "assay"]
    table = predictions[[*keys, "panel_id"]].copy()
    errors = []
    for col in ("ridge", "ensemble", "local_ridge", "local_ensemble", "addition", "calibrated_sum"):
        signed = (predictions[col] - predictions.observed) / predictions.scale
        table[col] = signed.abs()
        errors.append(col)
        if col in ("ridge", "ensemble"):
            table[col+"_bias"] = signed
            errors.append(col+"_bias")
    per_endpoint = table.groupby([*keys, "panel_id"], as_index=False)[errors].mean()
    per_endpoint = per_endpoint.merge(endpoint_groups(), left_on="panel_id", right_index=True, validate="many_to_one")
    if per_endpoint.panel_id.nunique() != 30 or per_endpoint.groupby(keys).size().ne(30).any():
        raise ValueError("Expected thirty scored programs per pair, scaling and assay.")
    grouped = per_endpoint.groupby([*keys, "endpoint_group"], as_index=False)[errors].mean()
    overall = per_endpoint.groupby(keys, as_index=False)[errors].mean().assign(endpoint_group="All hidden programs")
    return pd.concat([overall, grouped], ignore_index=True)
