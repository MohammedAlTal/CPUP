from itertools import combinations
from pathlib import Path

import pandas as pd


SUBUNITS = ("MED13L", "MED14", "MED16", "MED19", "MED22", "MED24")


def guide_inventory(source):
    """Count both ordered arrays for each Mediator pair using only Wessels observation metadata."""
    import h5py

    from ..cohort_audit_column import cohort_audit_column

    fields = {"role": "Guide.Class", "target": "perturbation", "construct": "CRISPRcas13_Array"}
    with h5py.File(source, "r") as handle:
        meta = pd.DataFrame({name: cohort_audit_column(handle, "obs/" + field) for name, field in fields.items()})
    records = []
    for a, b in combinations(SUBUNITS, 2):
        constructs = meta.loc[meta.role.eq("Dual") & meta.target.eq(f"{a}_{b}"), "construct"]
        first, second = f"{a}_g1:{b}_g2", f"{b}_g1:{a}_g2"
        if first >= second or constructs.empty or not constructs.isin([first, second]).all():
            raise ValueError(f"Unexpected guide-array metadata for {a}+{b}.")
        records.append({"pair_id": f"{a}+{b}", "target_a": a, "target_b": b,
                        "order_1_construct": first, "order_2_construct": second,
                        "order_1_cells": int(constructs.eq(first).sum()),
                        "order_2_cells": int(constructs.eq(second).sum())})
    return pd.DataFrame(records)


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description="Extract Wessels Mediator construct counts from obs only.")
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    guide_inventory(args.source).to_csv(args.output, index=False)
