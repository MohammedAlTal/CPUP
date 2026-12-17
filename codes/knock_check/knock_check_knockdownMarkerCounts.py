import numpy as np
import pandas as pd

from ..shared_programs.wessels_feature_axis import wessels_feature_axis
from ..wessels_single_counts import wessels_single_counts


def knockdown_marker_counts(handle, archive, cells, targets, markers):
    """Resolve each frozen stable ID against GEO before extracting its original human RNA counts."""
    axis = wessels_feature_axis(handle, archive)
    frozen = markers[["stable_gene_id", "wessels_symbol"]].drop_duplicates().set_index("stable_gene_id")
    if not frozen.index.is_unique or not frozen.wessels_symbol.is_unique or not axis.feature_id.is_unique:
        raise ValueError("The knockdown marker register requires a unique gene measurement per stable ID.")
    mapped = axis.set_index("feature_id").loc[frozen.index, "gene"]
    if (len(mapped) != 749 or not np.array_equal(mapped, frozen.wessels_symbol)
            or axis.gene[axis.gene.duplicated(keep=False)].isin(frozen.wessels_symbol).any()):
        raise ValueError("Mismatch between the Wessels endogenous axis and the 749 registered genes.")
    cells, counts, coverage = wessels_single_counts(handle, cells, targets, set(mapped))
    if set(coverage.index) != set(mapped):
        raise ValueError("Some frozen stable gene IDs are absent after the original control RNA checks.")
    ordered_ids = frozen.reset_index().set_index("wessels_symbol").loc[coverage.index, "stable_gene_id"]
    return cells, counts, pd.Index(ordered_ids, name="stable_gene_id")
