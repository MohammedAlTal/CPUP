import numpy as np
import pandas as pd

from .review_inputs import KEYS


def reciprocal_discovery(scored):
    """Discover same-direction large effects in either half and test the other across all eligible responses."""
    discovery = scored.loc[scored.seed.eq(4480)].pivot(index=KEYS, columns="half", values="half_direction")
    records = []
    for first, other in [("A", "B"), ("B", "A")]:
        for direction in ["above", "below", "all"]:
            selected = discovery[first].ne("ordinary") if direction == "all" else discovery[first].eq(direction)
            hits = selected & discovery[other].eq(discovery[first])
            ordinary = selected & discovery[other].eq("ordinary")
            n = int(selected.sum())
            records.append({"discovery_half": first, "confirmation_half": other, "direction": direction,
                            "eligible": len(discovery), "discoveries": n, "confirmed": int(hits.sum()),
                            "other_half_ordinary_or_mixed": int(ordinary.sum()),
                            "other_half_strict_opposite": int((selected & ~hits & ~ordinary).sum()),
                            "confirmation_rate": hits.sum() / n if n else np.nan})
    return pd.DataFrame(records)
