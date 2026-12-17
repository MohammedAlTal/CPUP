from collections import Counter

import pandas as pd


def marker_axis(review: pd.DataFrame, symbols: list[str], target_symbols: set[str]) -> pd.DataFrame:
    """Count exact unique non-target gene symbols on the external feature axis for each shared panel."""
    occurrences = Counter(symbols)
    rows = []
    for program in review.itertuples():
        markers = [gene for gene in str(program.eligible_markers).split("|") if gene and gene != "nan"]
        matches = [gene for gene in markers if occurrences[gene] == 1 and gene not in target_symbols]
        rows.append({
            "program_id": program.program_id, "shared_qc_marker_n": len(markers),
            "unique_external_nondirect_n": len(matches),
            "complete_fixed_panel_on_external_axis": bool(markers) and len(matches) == len(markers),
            "complete_and_at_least_four_markers": len(matches) == len(markers) and len(matches) >= 4,
            "at_least_four_axis_matches": len(matches) >= 4,
            "matching_symbols": "|".join(matches),
            "absent_symbols": "|".join(g for g in markers if not occurrences[g]),
            "ambiguous_symbols": "|".join(g for g in markers if occurrences[g] > 1),
            "direct_external_targets": "|".join(g for g in markers if g in target_symbols),
        })
    return pd.DataFrame(rows)
