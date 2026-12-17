import pandas as pd

from .condition_design import condition_design


def condition_inventory(labels: pd.Series) -> pd.DataFrame:
    """Count cells per annotated ORF combination without loading transcript measurements."""
    if labels.isna().any():
        raise ValueError("Some design labels are missing; audit these before counting conditions")
    rows = []
    for label, count in labels.value_counts().items():
        elements, targets = condition_design(label)
        controls = [x for x in elements if x not in targets]
        rows.append({
            "published_label": label, "target_key": "|".join(targets),
            "n_targets": len(targets), "n_construct_labels": len(elements),
            "control_constructs": "|".join(controls), "cells": count,
        })
    return pd.DataFrame(rows).sort_values(["n_targets", "target_key", "published_label"])
