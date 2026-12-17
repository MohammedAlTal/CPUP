import numpy as np
import pandas as pd

from .target_rank_correlation import target_rank_correlation


def marker_omission_tables(shifts: pd.DataFrame, panels: list[dict]) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Omit each marker from each four-marker primary score and summarize its effect on direction and ranking."""
    details = []
    summaries = []
    detail_columns = ["target", "panel_id", "marker", "full_score", "reduced_score", "signed_change",
                      "direction_reversal"]
    summary_columns = ["panel_id", "marker", "n_targets", "n_reversals", "spearman", "median_abs_change",
                       "max_abs_change"]
    for panel in panels:
        members = panel["markers"]
        if panel["role"] != "primary" or len(members) != 4:
            continue
        panel_shifts = shifts[members]
        full = panel_shifts.mean(axis=1)
        for marker in members:
            reduced = panel_shifts.drop(columns=marker).mean(axis=1)
            delta = reduced - full
            reversed_sign = np.sign(reduced) * np.sign(full) < 0
            details.append(pd.DataFrame({
                "panel_id": panel["id"], "marker": marker, "full_score": full, "reduced_score": reduced,
                "signed_change": delta, "direction_reversal": reversed_sign,
            }).reset_index())
            summaries.append({
                "panel_id": panel["id"], "marker": marker, "n_targets": len(full),
                "n_reversals": int(reversed_sign.sum()), "spearman": target_rank_correlation(full, reduced),
                "median_abs_change": delta.abs().median(), "max_abs_change": delta.abs().max(),
            })
    by_target = pd.concat(details, ignore_index=True) if details else pd.DataFrame(columns=detail_columns)
    return by_target[detail_columns], pd.DataFrame(summaries, columns=summary_columns)
