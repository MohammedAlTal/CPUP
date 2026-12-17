import pandas as pd


def parent_sensitivity(pair_rows, seed):
    """Omit one perturbed parent from the primary test scores and recalculate the matched MAE gain."""
    frame = pair_rows.loc[pair_rows.scenario.eq("mixed") & pair_rows.seed.eq(seed)]
    records = []
    for target in sorted(set(frame.target_a) | set(frame.target_b)):
        rest = frame.loc[frame.target_a.ne(target) & frame.target_b.ne(target)]
        for model in ("ridge", "ensemble"):
            gain = (rest[model + "_singles"] - rest[model + "_measured"]).mean()
            records.append(dict(dataset=rest.dataset.iloc[0], model=model, omitted_parent=target,
                                n_pairs=len(rest), absolute_gain=gain))
    return pd.DataFrame(records)
