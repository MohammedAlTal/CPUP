"""Classify one shared gene using the two screens' S control measurements."""
from math import isfinite

MINIMUM_DETECTION = 0.05
MINIMUM_CPM = 1.0


def gene_decision(rows: dict) -> str:
    """List every screen-specific failed eligibility rule, or retain the symbol."""
    reasons = []
    for dataset in ("norman", "wessels"):
        row = rows[dataset]
        for flag in ("is_screen_target", "is_unique_endogenous"):
            if str(row[flag]).lower() not in {"true", "false", "1", "0"}:
                raise ValueError(f"Unknown {dataset} status for {row['gene']}: {flag}={row[flag]}")
        if str(row["is_screen_target"]).lower() in {"true", "1"}:
            reasons.append(f"{dataset}:direct_target")
        if str(row["is_unique_endogenous"]).lower() not in {"true", "1"}:
            reasons.append(f"{dataset}:feature_unavailable_or_ambiguous")
            continue
        detection, cpm = float(row["control_detection_fraction"]), float(row["control_cpm"])
        if not (isfinite(detection) and 0 <= detection <= 1 and isfinite(cpm) and cpm >= 0):
            raise ValueError(f"Invalid S-control measurement for {row['gene']} in {dataset}")
        if detection < MINIMUM_DETECTION:
            reasons.append(f"{dataset}:detection_below_5pct")
        if cpm < MINIMUM_CPM:
            reasons.append(f"{dataset}:cpm_below_1")
    return "|".join(reasons)
