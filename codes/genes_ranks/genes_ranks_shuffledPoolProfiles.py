import numpy as np
import pandas as pd

from ..grouping_control.selected_gene_maps import selected_gene_maps
from ..target_holdout.matched_panel_scores import matched_panel_scores


def shuffled_pool_profiles(shifts, selected_indices, priorities):
    """Average seven groups of ten genes after sorting each pool by the shared random ranks."""
    slots = np.sort(selected_indices).reshape(7, 10)
    selected, maps = selected_gene_maps(slots, priorities)
    template = pd.DataFrame({"panel": np.repeat(np.arange(7), 10), "gene_index": np.arange(70)})
    return matched_panel_scores(shifts[:, selected], template, maps[1:])
