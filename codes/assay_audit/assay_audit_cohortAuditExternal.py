import h5py
import numpy as np
import pandas as pd

from .cohort_audit_column import cohort_audit_column
from .cohort_audit_targets import cohort_audit_targets
from .norman_pair_inventory import norman_pair_inventory


def cohort_audit_external(handle: h5py.File, dataset: str, totals: np.ndarray, genes: np.ndarray) -> tuple:
    """Count named conditions and apply the existing support rule to each external pair."""
    cells = pd.DataFrame(index=pd.RangeIndex(len(totals)))
    if dataset == "wessels":
        cells["guide_identity"] = cohort_audit_column(handle, "obs/perturbation")
        cells["gemgroup"] = cohort_audit_column(handle, "obs/10X_lane")
        slots = cells["guide_identity"].str.split("_", expand=True).replace("control", None)
        classes = pd.Series(cohort_audit_column(handle, "obs/Guide.Class"))
        expected = classes.map({"NT": 0, "Single": 1, "Dual": 2})
        if not (slots.count(axis=1).eq(expected) & expected.eq(handle["obs/nperts"][:])).all():
            raise ValueError("Wessels labels disagree with the recorded perturbation classes.")
        symbols = cohort_audit_column(handle, "var/gene_symbol")
        if not np.array_equal(genes, handle["var/ncounts"][:]):
            raise ValueError("Wessels feature totals differ from var/ncounts.")
        boundary = list(symbols).index("eGFP")
        engineered = ["eGFP", "Blast", "Cas9", "Puro", "Cas13d", "AsCas12a", "MeCP2", "KRAB"]
        if list(symbols[boundary:boundary + len(engineered)]) != engineered:
            raise ValueError("Check the annotated Wessels feature boundary.")
        library = handle["obs/ncounts"][:]
        arrays = pd.Series(cohort_audit_column(handle, "obs/CRISPRcas13_Array"))
        array_counts = arrays[classes.eq("Dual")].groupby(cells["guide_identity"]).nunique()
        details = {
            "features_before_engineered_block": boundary,
            "features_in_or_after_engineered_block": len(symbols) - boundary,
            "counts_before_engineered_block": int(genes[:boundary].sum()),
            "obs_ncounts_sum": int(library.sum()),
            "obs_ncounts_mismatches": int(np.count_nonzero(totals != library)),
            "var_ncounts_mismatches": 0,
            "controls_by_lane": cells.loc[classes.eq("NT"), "gemgroup"].value_counts().sort_index().to_dict(),
            "minimum_lanes_per_condition": int(cells.groupby("guide_identity")["gemgroup"].nunique().min()),
            "pairs_by_array_count": array_counts.value_counts().sort_index().to_dict(),
        }
    else:
        cells["guide_identity"] = cohort_audit_column(handle, "obs/condition")
        cells["gemgroup"] = cohort_audit_column(handle, "obs/Well")
        first = pd.Series(cohort_audit_column(handle, "obs/Drug1"))
        second = pd.Series(cohort_audit_column(handle, "obs/Drug2"))
        if not cells["guide_identity"].eq(first + "+" + second).all():
            raise ValueError("Check ComboSciPlex drug labels.")
        slots = pd.concat([first, second], axis=1).replace("control", None)
        if not np.array_equal(slots.isna().all(axis=1), handle["obs/control"][:]):
            raise ValueError("Check ComboSciPlex vehicle controls.")
        symbols = cohort_audit_column(handle, "var/gene_short_name")
        wells = cells.groupby("guide_identity")["gemgroup"].nunique()
        details = {
            "obs_total_counts_mismatches": int(np.count_nonzero(totals != handle["obs/total_counts"][:])),
            "obs_n_umi_mismatches": int(np.count_nonzero(totals != handle["obs/n.umi"][:])),
            "wells": int(cells["gemgroup"].nunique()),
            "wells_per_condition": sorted(map(int, wells.unique())),
            "max_conditions_per_well": int(cells.groupby("gemgroup")["guide_identity"].nunique().max()),
        }
    cells = cells.join(cohort_audit_targets(slots))
    cells["guide_pass"] = True
    pairs, singles = norman_pair_inventory(cells, totals)
    details["single_only"] = sorted(set(singles.index) - set(pairs.target_a) - set(pairs.target_b))
    details["singles_below_30"] = singles[singles.lt(30)].to_dict()
    return symbols, singles, pairs, int(cells["target_a"].isna().sum()), details
