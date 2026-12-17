import numpy as np
import pandas as pd
from scipy.stats import spearmanr


def guide_repeatability(measured, panels, programs, scenarios):
    """Summarize measured-score agreement across paired cell views for the same 86 conditions."""
    rows = []
    for i, scenario in enumerate(scenarios):
        for j, panel in enumerate(panels):
            for k, program in enumerate(programs[j]):
                a, b = measured[i, :, :, j, k]
                rows.append(dict(scenario=scenario, panel=panel, program=program, score_index=k,
                                 n_markers=(9, 4)[k], n_pairs=len(a), spearman=spearmanr(a, b).statistic,
                                 pearson=np.corrcoef(a, b)[0, 1], native_mae=np.abs(a-b).mean()))
    return pd.DataFrame(rows)
