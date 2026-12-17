import numpy as np
import pandas as pd


def cohort_audit_targets(slots: pd.DataFrame) -> pd.DataFrame:
    """Move a lone target into the first slot and alphabetize double targets."""
    if slots.shape[1] != 2:
        raise ValueError("The pair audit expects two condition slots.")
    targets = pd.DataFrame({"target_a": slots.bfill(axis=1)[0], "target_b": slots[1].where(slots[0].notna())})
    paired = targets["target_b"].notna()
    targets.loc[paired] = np.sort(targets.loc[paired].to_numpy(), axis=1)
    return targets
