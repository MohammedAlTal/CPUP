from pathlib import Path

import numpy as np
import pandas as pd

from .error_norman_cells import error_norman_cells
from .error_norman_views import error_norman_views
from .variance_inputs import variance_inputs


def error_norman(root: Path) -> dict:
    """Repartition the same development cells 50 times with four disjoint views per seed."""
    reference, _, _ = variance_inputs(root / "results")
    singles, doubles, panels = error_norman_cells(root, reference)
    seeds = np.arange(44810,44860)
    s, sv, sn = error_norman_views(singles, panels, seeds, 0)
    d, dv, dn = error_norman_views(doubles, panels, seeds, 1)
    for key, score, counts in [("single",s,sn), ("double",d,dn)]:
        np.testing.assert_array_equal(counts[0].sum(0)[1:],reference[key+"_n"])
        np.testing.assert_allclose(score,reference[key+"s"],atol=1e-12,rtol=0)
    targets = pd.Index(reference["targets"])
    parents = np.column_stack([reference["target_a"],reference["target_b"]])
    a,b = [targets.get_indexer(names) for names in parents.T]
    full = d-s[a]-s[b]
    expected = reference["doubles"]-reference["singles"][a]-reference["singles"][b]
    np.testing.assert_allclose(full,expected,atol=1e-12,rtol=0)
    views = dv-sv[:,:,a]-sv[:,:,b]
    if views.shape != (50,4,104,4) or not np.isfinite(views).all():
        raise ValueError("Unexpected Norman view dimensions or residuals.")
    return dict(views=views,full=full,parents=parents,programs=reference["panels"],seeds=seeds,
                support=np.concatenate((sn,dn),axis=2),
                conditions=np.array(["S_control",*reference["targets"],"D_control",
                                     *("+".join(row) for row in parents)]))
