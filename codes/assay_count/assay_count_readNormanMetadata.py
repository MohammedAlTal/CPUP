"""Read matrix axes and resolve the corresponding guide calls."""

from pathlib import Path

import pandas as pd


def read_norman_metadata(paths: dict[str, Path]) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Read both matrix axes, join guide calls by barcode and identify the sorted targets."""
    features = pd.read_csv(
        paths["features"], sep="\t", header=None, names=["ensembl_id", "symbol"],
        dtype=str, keep_default_na=False,
    )
    barcodes = pd.read_csv(
        paths["barcodes"], header=None, names=["barcode"], dtype=str, keep_default_na=False,
    )
    guides = pd.read_csv(paths["guides"]).rename(columns={"cell_barcode": "barcode"})
    if not guides["barcode"].isin(barcodes["barcode"]).all():
        raise ValueError("Some assigned barcodes do not match the barcode axis.")
    cells = barcodes.merge(guides, on="barcode", how="left", sort=False, validate="one_to_one")
    cells["gemgroup"] = cells["gemgroup"].astype("Int64")
    cells["number_of_cells"] = cells["number_of_cells"].astype("Int64")
    cells["good_coverage"] = cells["good_coverage"].astype("boolean")
    cells["guide_pass"] = (
        cells["good_coverage"].fillna(False)
        & cells["number_of_cells"].eq(1).fillna(False)
        & cells["guide_identity"].notna()
    ).astype(bool)
    calls = cells["guide_identity"].dropna().unique()
    parsed = {}
    for call in calls:
        construct = call.split("__", maxsplit=1)[0]
        slots = construct.split("_")
        if len(slots) != 2 or not all(slots):
            raise ValueError(f"Unrecognized two-slot construct: {call}")
        targets = sorted(
            slot for slot in slots
            if not (slot.startswith("NegCtrl") and slot[7:].isdigit())
        )
        parsed[call] = (construct, *(targets + [None] * (2 - len(targets))))
    annotation = pd.DataFrame.from_dict(
        parsed, orient="index", columns=["construct", "target_a", "target_b"],
    )
    cells = cells.join(annotation, on="guide_identity", validate="many_to_one")
    return features, cells
