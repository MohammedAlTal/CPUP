import numpy as np
from sklearn.metrics import average_precision_score


def summarize_event_calls(rows, name, within_pair=False):
    """Count measured events and correct signed calls at the frozen per-fold inspection budget."""
    truth = rows.event_direction.to_numpy()
    event = truth != 0
    score = rows[name + "_score"].to_numpy()
    called = rows[name + "_call"].to_numpy()
    sign = rows[name + "_sign"].to_numpy()
    hit = called & event
    true_positives = int(hit.sum())
    summary = dict(candidates=len(rows), n_pairs=rows.pair_id.nunique(), events=int(event.sum()),
                   calls=int(called.sum()), hits=true_positives, prevalence=event.mean(),
                   average_precision=average_precision_score(event, score) if event.any() else np.nan,
                   precision=true_positives / called.sum() if called.any() else np.nan,
                   recall=true_positives / event.sum() if event.any() else np.nan,
                   correct_sign_hits=int((hit & (sign == truth)).sum()))
    for direction, label in [(1, "above"), (-1, "below")]:
        present = truth == direction
        recovered = int((called & present & (sign == direction)).sum())
        summary[f"{label}_events"] = int(present.sum())
        summary[f"{label}_signed_hits"] = recovered
        summary[f"{label}_signed_recall"] = recovered / present.sum() if present.any() else np.nan
    if within_pair:
        values = []
        for inds in rows.groupby("pair_id", sort=False).indices.values():
            if event[inds].any():
                values.append(average_precision_score(event[inds], score[inds]))
        summary.update(event_positive_pairs=len(values), within_pair_ap=np.mean(values) if values else np.nan)
    return summary
