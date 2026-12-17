from itertools import combinations

import pandas as pd


def lower_order_support(conditions: pd.DataFrame, minimum_cells: int) -> pd.DataFrame:
    """Enumerate observed combinations and require matched lower orders and a reference at the chosen support floor."""
    if minimum_cells < 1:
        raise ValueError("Minimum cell support must be positive")
    rows = []
    lookup = conditions.groupby("target_key")["cells"].sum().to_dict()
    for targets_key, own_count in sorted(lookup.items()):
        targets = targets_key.split("|") if targets_key else []
        if len(targets) not in (2, 3):
            continue
        singles = list(targets)
        lower_pairs = ["|".join(p) for p in combinations(targets, 2)] if len(targets) == 3 else []
        singles_supported = all(lookup.get(s, 0) >= minimum_cells for s in singles)
        pairs_supported = all(lookup.get(p, 0) >= minimum_cells for p in lower_pairs)
        reference_count = int(lookup.get("", 0))
        unsupported = [s for s in singles + lower_pairs if lookup.get(s, 0) < minimum_cells]
        rows.append({
            "n_targets": len(targets), "targets": targets_key, "cells": int(own_count),
            "single_cell_counts": " | ".join(f"{s}={int(lookup.get(s, 0))}" for s in singles),
            "lower_order_pair_cell_counts": " | ".join(f"{p}={int(lookup.get(p, 0))}" for p in lower_pairs),
            "all_singles_supported": singles_supported,
            "all_lower_pairs_supported": pairs_supported if lower_pairs else None,
            "own_condition_supported": own_count >= minimum_cells,
            "missing_or_low_lower_conditions": " ; ".join(unsupported),
            "no_target_reference_cells": reference_count,
            "minimum_cells": minimum_cells,
            "pooled_count_support_including_reference": own_count >= minimum_cells and
            singles_supported and pairs_supported and reference_count >= minimum_cells,
        })
    return pd.DataFrame(rows)
