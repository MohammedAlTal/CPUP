from hashlib import sha256


def audit_pair_views(cells, mask_a, mask_b, dataset, view, seed):
    """Check disjoint cell sets and save counts and barcode digests by assay role for each side."""
    if (mask_a & mask_b).any() or cells.barcode.duplicated().any():
        raise ValueError("Measurement A and B must use disjoint cell barcodes.")
    entries = []
    for side, keep in [("A", mask_a), ("B", mask_b)]:
        selected = cells.loc[keep]
        for role, block in selected.groupby("condition_role", sort=True):
            digest = sha256("".join(block.barcode.sort_values() + "\n").encode()).hexdigest()
            entries.append({"dataset": dataset, "view": view, "seed": seed, "half": side, "role": role,
                            "count": len(block), "sorted_barcode_sha256": digest})
    return entries
