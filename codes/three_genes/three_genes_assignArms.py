import numpy as np
import pandas as pd

TREATMENTS = ["tunicamycin", "thapsigargin", "DMSO"]
ARMS = ["control", "ATF6", "EIF2AK3", "ERN1", "ATF6+EIF2AK3", "ATF6+ERN1", "EIF2AK3+ERN1", "ATF6+EIF2AK3+ERN1"]
GUIDES = dict(zip(["3x_neg_ctrl_pMJ144-1", "3x_neg_ctrl_pMJ144-2", "ATF6_only_pMJ145", "PERK_only_pMJ146",
                   "IRE1_only_pMJ148", "ATF6_PERK_pMJ150", "ATF6_IRE1_pMJ152", "PERK_IRE1_pMJ154",
                   "ATF6_PERK_IRE1_pMJ158"], [ARMS[0], *ARMS]))


def assign_arms(barcodes, identities):
    """Assign eight factorial arms within treatment and split each construct into two cell halves."""
    cells = pd.read_csv(identities)
    keep = cells["good coverage"].eq(True) & cells["number of cells"].eq(1) & cells["guide identity"].isin(GUIDES)
    cells = cells.loc[keep, ["cell BC", "guide identity"]].sort_values("cell BC").reset_index(drop=True)
    cells["treatment"] = cells["cell BC"].str.rsplit("-", n=1).str[-1].map(dict(zip("123", TREATMENTS)))
    cells["arm"] = cells["guide identity"].map(GUIDES)
    axis = pd.Index(pd.read_csv(barcodes, sep="\t", header=None)[0])
    # Guide calls without a corresponding RNA barcode cannot contribute an expression measurement.
    cells = cells.loc[cells["cell BC"].isin(axis)].reset_index(drop=True)
    positions = axis.get_indexer(cells["cell BC"])
    if not axis.is_unique or cells["cell BC"].duplicated().any() or (positions < 0).any() or cells.treatment.isna().any():
        raise ValueError("Unknown or duplicated 10X005 cell identity.")
    sizes = cells.groupby(["treatment", "arm"]).size()
    if len(sizes) != 24 or sizes.min() < 30:
        raise ValueError("An arm is unavailable in at least one treatment.")
    half = np.zeros(len(cells), dtype=np.int16)
    rng = np.random.default_rng(4480)
    for _, ix in cells.groupby(["treatment", "guide identity"], sort=True).indices.items():
        half[rng.permutation(ix)[len(ix)//2:]] = 1
    treatment = pd.Index(TREATMENTS).get_indexer(cells.treatment)
    arm = pd.Index(ARMS).get_indexer(cells.arm)
    groups = np.full(len(axis), -1, dtype=np.int16)
    groups[positions] = (treatment * len(ARMS) + arm) * 2 + half
    cells["half"] = np.where(half == 0, "A", "B")
    return groups, cells.groupby(["treatment", "arm", "guide identity", "half"]).size().rename("cells").reset_index()
