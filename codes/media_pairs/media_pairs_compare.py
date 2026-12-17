"""Compare the Wessels ribosome-biogenesis response across all assayed Mediator pairs."""

import argparse
from pathlib import Path

from .frozen_inputs import frozen_inputs
from .measurement_views import PROGRAM, measurement_views
from .pair_inventory import pair_inventory
from .summarize_pairs import summarize_pairs
from .save_comparison import save_comparison


def main():
    """Verify released measurements, summarize all eligible pairs and save the signed cutoff evidence."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--output-dir", type=Path)
    args = parser.parse_args()
    output = args.output_dir or args.root / "results/mediator_pairs"
    receipts = frozen_inputs(args.root)
    inventory = pair_inventory(args.root)
    pooled, mixed, ordered = measurement_views(args.root, inventory)
    pairs = summarize_pairs(inventory, pooled, mixed, ordered)
    tables = {"pair-comparison.csv": pairs, "order-views.csv": ordered, "pooled-views.csv": pooled,
              "mixed-half-views.csv": mixed}
    counts = {"assayed": len(pairs), "pooled_eligible": int(pairs.pooled_eligible.sum()),
              "order_eligible": int(pairs.order_eligible.sum())}
    for direction in ["above", "below"]:
        counts[f"pooled_{direction}"] = int(pairs.pooled_direction.eq(direction).sum())
        counts[f"all_orders_{direction}"] = int(pairs[f"all_orders_{direction}"].sum())
        counts[f"strict_{direction}"] = int(pairs[f"strict_{direction}"].sum())
    save_comparison(output, tables, counts, "360c017758e8ef3f17b0b77aa9c1b24474333690", PROGRAM, receipts)
    print(f"{counts['strict_above']} above and {counts['strict_below']} below among "
          f"{counts['order_eligible']} jointly evaluable Mediator pairs.")


if __name__ == "__main__":
    main()
