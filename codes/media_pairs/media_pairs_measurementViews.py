import numpy as np
import pandas as pd

from .cutoff_ratios import cutoff_ratios


PROGRAM = "ribosome_biogenesis_nucleolar"


def measurement_views(root, inventory):
    """Recover all pooled, mixed-half and reciprocal-guide measurements for this panel and tested pairs."""
    release = root / "results/knockdown_replication"
    cutoffs = pd.read_csv(release / "event-cutoffs.csv", float_precision="round_trip")
    designs = [
        ("full", inventory.pooled_eligible, {}),
        ("half", inventory.pooled_eligible, {"seed": range(4500, 4510), "half": ["A", "B"]}),
        ("guide-order", inventory.order_eligible, {"seed": [4500], "half": ["A", "B"],
                                                  "assignment": ["primary", "swapped"]}),
    ]
    tables = []
    for name, eligible, strata in designs:
        data = pd.read_csv(release / f"{name}-residuals.csv.gz", float_precision="round_trip")
        pairs = inventory.loc[eligible].set_index("pair_id")
        data = data.loc[data.program_id.eq(PROGRAM) & data.pair_id.isin(pairs.index)].copy()
        keys = ["pair_id", *strata]
        expected = pd.MultiIndex.from_product([pairs.index, *strata.values()], names=keys)
        actual = pd.MultiIndex.from_frame(data[keys])
        if (not actual.is_unique or len(data) != len(expected) or not expected.isin(actual).all()
                or not data.development_fold.eq(data.pair_id.map(pairs.development_fold)).all()):
            raise ValueError(f"Incomplete or misaligned {name} measurements.")
        tables.append(cutoff_ratios(data, cutoffs).sort_values(keys).reset_index(drop=True))
    pooled, mixed, ordered = tables
    ordered = ordered.rename(columns={"half": "parent_half"})
    first = ordered.assignment.eq("primary") == ordered.parent_half.eq("A")
    ordered["guide_order"] = np.where(first, 1, 2)
    metadata = inventory.set_index("pair_id")
    for column, field in [("double_cells", "cells"), ("construct", "construct")]:
        ordered[column] = np.where(first, ordered.pair_id.map(metadata["order_1_" + field]),
                                   ordered.pair_id.map(metadata["order_2_" + field]))
    return pooled, mixed, ordered.sort_values(["pair_id", "guide_order", "parent_half"]).reset_index(drop=True)
