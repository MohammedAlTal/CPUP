import numpy as np
import pandas as pd

from .stratified_pca_sample import stratified_pca_sample


def select_pca_cells(eligible: pd.DataFrame) -> pd.DataFrame:
    """Draw lane-stratified cells, split control and repeatability roles, and hold out complete targets."""
    eligible = eligible.rename(columns={"single_target": "target"}).copy()
    singles = eligible.loc[eligible.condition_role.eq("single")]
    controls = eligible.loc[eligible.condition_role.eq("S_control")].copy()
    targets = sorted(singles.target.unique())
    if (len(targets) != 105 or len(singles) != 47_269 or len(controls) != 2_425
            or len(eligible) != len(singles) + len(controls) or not eligible.barcode.is_unique):
        raise ValueError("Unexpected eligible Norman singles or S controls.")
    rng = np.random.default_rng(4483)
    assigned = {target: i % 5 + 1 for i, target in
                enumerate(np.random.default_rng(4484).permutation(targets))}
    samples = []
    for target, block in singles.groupby("target", sort=True):
        take = stratified_pca_sample(block, ["gemgroup"], 64, rng)
        take["fold"] = assigned[target]
        take["role"] = "single"
        samples.append(take)
    controls = stratified_pca_sample(controls, ["gemgroup", "construct"], 1000, rng)
    controls["target"] = ""
    controls["fold"] = 0
    controls["role"] = "fit_control"
    offset = 0
    for _, block in controls.groupby(["gemgroup", "construct"], sort=True):
        ix = rng.permutation(block.sort_values("barcode").index)
        controls.loc[ix[(np.arange(len(ix)) + offset) % 2 == 1], "role"] = "reference_control"
        offset = (offset + len(ix)) % 2
    cells = pd.concat([*samples, controls], ignore_index=True).sort_values("barcode").reset_index(drop=True)
    cells["half"] = "A"
    cells["half_stratum"] = np.where(cells.role.eq("single"), cells.target, cells.construct)
    offset = 0
    for _, block in cells.groupby(["role", "half_stratum", "gemgroup"], sort=True):
        ix = rng.permutation(block.index)
        cells.loc[ix[(np.arange(len(ix)) + offset) % 2 == 1], "half"] = "B"
        offset = (offset + len(ix)) % 2
    if (len(cells) != 7720 or set(cells[cells.role.ne("single")].groupby("role").size()) != {500}
            or cells.loc[cells.role.eq("single")].groupby("fold").target.nunique().ne(21).any()):
        raise ValueError("Sampling did not produce the planned cells or folds.")
    return cells[["barcode", "target", "gemgroup", "construct", "role", "fold", "half", "library_umis"]]
