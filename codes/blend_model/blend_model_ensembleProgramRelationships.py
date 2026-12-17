from itertools import combinations

import pandas as pd

from .ensemble_display import PRIMARY_PROGRAMS, RELATIONSHIP_SOURCES
from .target_rank_correlation import target_rank_correlation


def ensemble_program_relationships(scored: pd.DataFrame) -> pd.DataFrame:
    """Correlate each pair of programs across the same double activations for RNA and each forecast."""
    values = scored.pivot(index=["target_a", "target_b"], columns="panel_id", values=list(RELATIONSHIP_SOURCES))
    records = []
    for first, second in combinations(PRIMARY_PROGRAMS, 2):
        measured = target_rank_correlation(values["observed_shift", first], values["observed_shift", second])
        for source in RELATIONSHIP_SOURCES:
            rho = target_rank_correlation(values[source, first], values[source, second])
            records.append({
                "program_a": first, "program_b": second, "source": source, "n_pairs": len(values),
                "spearman_rho": rho, "measured_rho": measured, "rho_minus_measured": rho - measured,
                "absolute_rho_difference": abs(rho - measured),
            })
    return pd.DataFrame(records)
