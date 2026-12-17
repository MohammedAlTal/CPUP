"""Measure the Wessels ribosome-biogenesis response in MED24 pairs with non-Mediator targets."""

import argparse
from pathlib import Path

from ..mediator_pairs.frozen_inputs import frozen_inputs
from ..mediator_pairs.measurement_views import PROGRAM, measurement_views
from ..mediator_pairs.save_comparison import save_comparison
from ..mediator_pairs.summarize_pairs import summarize_pairs
from .align_orders import align_orders
from .partner_inventory import partner_inventory


def main():
    """Score both guide orders for every eligible partner and retain incomplete pairs with their reasons."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--output-dir", type=Path)
    args = parser.parse_args()
    output = args.output_dir or args.root / "results/med24_partners"
    inputs = frozen_inputs(args.root, {
        "mkd/project/planning/external/med24-partner-design.md":
            "bfdff7e6fbc5b3e3053fe9794efe0ac2f5f3b211b5c1a6468d3156a7f3823329",
        "results/med24_partners/source/guide-order-support.csv":
            "2d67cd9c288dd0f1653c85a3be36a6f80f585088f54279e37fcee97620379eba",
    })
    inventory = partner_inventory(args.root)
    pooled, mixed, ordered = measurement_views(args.root, inventory)
    pairs = summarize_pairs(inventory, pooled, mixed, ordered)
    pairs, ordered = align_orders(pairs, ordered)
    comparable = pairs.loc[pairs.order_eligible]
    counts = {"assayed": len(pairs), "pooled_eligible": int(pairs.pooled_eligible.sum()),
              "order_eligible": len(comparable)}
    for direction in ["above", "below"]:
        counts[f"pooled_{direction}"] = int(pairs.pooled_direction.eq(direction).sum())
        counts[f"pooled_{direction}_among_order_eligible"] = int(comparable.pooled_direction.eq(direction).sum())
        counts[f"all_orders_{direction}"] = int(comparable[f"all_orders_{direction}"].sum())
        counts[f"strict_{direction}"] = int(comparable[f"strict_{direction}"].sum())
    for field in ["pooled_log_above_addition", "pooled_log_smaller_decline"]:
        counts[f"{field}_among_pooled_eligible"] = int(pairs[field].sum())
        counts[f"{field}_among_order_eligible"] = int(comparable[field].sum())
    counts["positive_all_16_order_measurements"] = int(comparable.order_measurements_above_zero_of_16.eq(16).sum())
    tables = {"pair-comparison.csv": pairs, "order-views.csv": ordered, "pooled-views.csv": pooled,
              "mixed-half-views.csv": mixed}
    save_comparison(output, tables, counts, "193ee6e9a8f9ba48aa5e172edc92223d14420080", PROGRAM, inputs)
    print(f"{counts['strict_above']} above and {counts['strict_below']} below among {len(comparable)} "
          f"order-comparable outside partners ({len(pairs)} assayed).")


if __name__ == "__main__":
    main()
