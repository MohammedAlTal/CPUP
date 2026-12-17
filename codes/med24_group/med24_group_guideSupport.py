"""Extract guide counts for assayed MED24 pairs outside Mediator from Wessels cell metadata."""

import argparse
from pathlib import Path

import pandas as pd

from ..mediator_pairs.guide_inventory import SUBUNITS


def guide_support(source):
    """Count the original guide constructs in physical order for each MED24 partner outside Mediator."""
    import h5py

    from ..cohort_audit_column import cohort_audit_column

    fields = {"role": "Guide.Class", "targets": "perturbation", "construct": "CRISPRcas13_Array"}
    with h5py.File(source, "r") as handle:
        cells = pd.DataFrame({name: cohort_audit_column(handle, "obs/" + field) for name, field in fields.items()})
    dual = cells.loc[cells.role.eq("Dual")].copy()
    dual[["target_a", "target_b"]] = dual.targets.str.split("_", expand=True)
    outside = ((dual.target_a.eq("MED24") & ~dual.target_b.isin(SUBUNITS)) |
               (dual.target_b.eq("MED24") & ~dual.target_a.isin(SUBUNITS)))
    records = []
    for (a, b), block in dual.loc[outside].groupby(["target_a", "target_b"], sort=True):
        orders = sorted([f"{a}_g1:{b}_g2", f"{b}_g1:{a}_g2"])
        if not block.construct.isin(orders).all():
            raise ValueError(f"Unexpected Wessels guide construct for {a}+{b}.")
        records.append({"pair_id": f"{a}+{b}", "target_a": a, "target_b": b,
                        "partner": b if a == "MED24" else a,
                        "order_1_construct": orders[0], "order_2_construct": orders[1],
                        "order_1_cells": int(block.construct.eq(orders[0]).sum()),
                        "order_2_cells": int(block.construct.eq(orders[1]).sum())})
    return pd.DataFrame(records)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    guide_support(args.source).to_csv(args.output, index=False)
