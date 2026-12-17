from itertools import combinations

import pandas as pd

from .guide_inventory import SUBUNITS
from .resolve_pair_support import resolve_pair_support


def pair_inventory(root):
    """Join every assayed Mediator combination to its parent, pooled and reciprocal-guide support."""
    path = root / "results"
    guides = pd.read_csv(path / "mediator_pairs/source/guide-order-support.csv")
    audit = pd.read_csv(path / "cohort_audit/external-pair-support.csv").query("dataset == 'wessels'")
    expected = {f"{a}+{b}" for a, b in combinations(SUBUNITS, 2)}
    return resolve_pair_support(root, guides, expected, audit)
