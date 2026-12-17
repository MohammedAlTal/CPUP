import numpy as np
import pandas as pd

from ..wessels_single_cells import wessels_single_cells
from .wessels_feature_axis import wessels_feature_axis


def screen_sources(root, dataset, handle, archive):
    """Select the frozen single and S-control identities and resolve the endogenous feature axis."""
    if dataset == "norman":
        path = root / "data/program-panels/k562-review-v1/single-and-control-counts.csv.gz"
        keep = ["barcode", "condition_role", "single_target", "construct", "gemgroup", "library_umis"]
        cells = pd.read_csv(path, usecols=keep, keep_default_na=False)
        cells["condition"] = np.where(cells.condition_role.eq("S_control"), cells.construct, cells.single_target)
        barcodes = pd.Index(np.char.decode(handle["obs"].fields("index")[:].astype("S"), "utf-8"))
        cells["source_row"] = barcodes.get_indexer(cells.barcode)
        cells = cells.set_index("source_row").sort_index()
        genes = pd.DataFrame({"feature_id": np.char.decode(handle["var"]["index"].astype("S"), "utf-8"),
                              "gene": handle["uns/gene_symbols_categories"].asstr()[:][handle["var"]["gene_symbols"]]})
        targets = set(cells.loc[cells.condition_role.eq("single"), "single_target"])
        targets.update({"FOXL2NB", "CBARP", "RP5-862P8.2", "RHOXF2B"})
        expected = {"single": 47269, "S_control": 2425}
    elif dataset == "wessels":
        cells, assignment, support = wessels_single_cells(handle, 4480)
        saved = root / "results/wessels_singles"
        pd.testing.assert_frame_equal(assignment, pd.read_csv(saved / "control-roles.csv"), check_dtype=False)
        pd.testing.assert_frame_equal(support, pd.read_csv(saved / "single-support.csv").set_index("target"),
                                      check_dtype=False)
        genes = wessels_feature_axis(handle, archive)
        targets = set(support.index) | {"VPRBP", "DCAF1"}
        expected = {"single": 2146, "S_control": 142}
    else:
        raise ValueError(f"Unknown screen {dataset}.")
    if (cells.condition_role.value_counts().to_dict() != expected or cells.index.min() < 0
            or not cells.index.is_unique or not cells.barcode.is_unique or not genes.feature_id.is_unique):
        raise ValueError(f"{dataset} selection no longer matches the frozen singles and controls.")
    return cells, genes, targets
