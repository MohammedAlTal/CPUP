from .response_direction import response_direction


def confirm_responses(halves, cutoffs, nominations, split_keys):
    """Adjudicate pooled nominations against both independently measured halves of each split."""
    event = ["pair_id", "program_id", "development_fold"]
    scored = response_direction(halves, cutoffs)
    split = scored.pivot(index=[*split_keys, *event], columns="half", values="direction")
    if set(split.columns) != {"A", "B"} or split.isna().any().any():
        raise ValueError("Each response must have exactly one observation in both halves.")
    split = split.rename(columns={"A": "direction_a", "B": "direction_b"}).reset_index()
    scored = split.merge(nominations[[*event, "full_direction"]], on=event, validate="many_to_one")
    scored["confirmed"] = scored.direction_a.eq(scored.full_direction) & scored.direction_b.eq(scored.full_direction)
    return scored
