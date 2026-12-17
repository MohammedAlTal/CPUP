"""Evaluate one original Ahlmann–Eltze train/validation/test split in program space."""
import numpy as np
import pandas as pd

from bench_score_fitProgramForecasts import fit_program_forecasts


PUBLISHED = {
    "additive_model": "Addition", "gears": "GEARS", "scgpt": "scGPT", "scfoundation": "scFoundation",
    "scbert": "scBERT", "geneformer": "Geneformer", "uce": "UCE", "cpa": "CPA", "no_change": "No change",
}
LABELS = {**PUBLISHED, "cpup_calibrated_sum": "CPUP calibrated sum", "cpup_ridge": "CPUP program ridge"}


def score_program_split(archive, seed, complete, all_markers_informative):
    """Test all methods on identical expression units, programs and untouched pair rows."""
    programs = archive["programs"]
    conditions = pd.Index(archive[f"{seed}_condition"])
    roles = archive[f"{seed}_role"]
    full = pd.DataFrame(archive[f"{seed}_ground_truth"], index=conditions, columns=programs)
    singles = conditions.str.endswith("+ctrl")
    doubles = ~conditions.str.contains("ctrl", regex=False)
    control = full.loc["ctrl"].to_numpy()
    shifts = full - control
    if not conditions.is_unique or singles.sum() != 100 or not np.all(roles[singles] == "train"):
        raise ValueError("The benchmark must supply exactly 100 distinct training singles.")
    scale = np.maximum(0.05, np.sqrt(np.mean(shifts.loc[singles].to_numpy() ** 2, axis=0)))
    pairs = conditions[doubles]
    train = roles[doubles] == "train"
    query = pairs[~train]
    query_role = roles[doubles][~train]
    if train.sum() != 62 or len(query) != 62 or sum(query_role == "val") != 31 or sum(query_role == "test") != 31:
        raise ValueError("Expected 62 training, 31 validation and 31 test doubles.")
    if not np.array_equal(conditions[roles != "train"], query):
        raise ValueError("Archived prediction rows must match the 62 query pairs in order.")
    parents = pairs.str.split("+", expand=True, regex=False)
    a, b = [shifts.loc[parents.get_level_values(i) + "+ctrl"].to_numpy() for i in (0, 1)]
    predictions = fit_program_forecasts(a[train], b[train], shifts.loc[pairs[train]].to_numpy(), a[~train], b[~train], scale)
    for method in PUBLISHED:
        if method == "no_change":
            predictions[method] = np.zeros_like(a[~train])
        else:
            predictions[method] = archive[f"{seed}_{method}"] - control
    np.testing.assert_allclose(predictions["additive_model"], a[~train] + b[~train], rtol=0, atol=2e-6)
    observed = shifts.loc[query].to_numpy()
    scopes = {"complete_markers": complete}
    varying = np.ptp(full.loc[singles | (conditions == "ctrl")].to_numpy(), axis=0) > 0
    scopes["variable_programs"] = complete & varying
    scopes["all_markers_variable"] = complete & all_markers_informative
    if not np.all(complete):
        scopes["available_markers"] = np.ones(len(programs), dtype=bool)
    split_rows, program_rows, pair_rows = [], [], []
    for method, forecast in predictions.items():
        error = np.abs(forecast - observed)
        scaled = error / scale
        for i, program in enumerate(programs):
            program_rows.append(dict(seed=seed, method=method, label=LABELS[method], program_id=program,
                                     n_pairs=len(query), single_scale=scale[i], standardized_mae=scaled[:, i].mean(),
                                     native_mae=error[:, i].mean(),
                                     control_single_variable=bool(varying[i]),
                                     heldout_variable=bool(np.ptp(observed[:, i]) > 0)))
        for scope, take in scopes.items():
            split_rows.append(dict(seed=seed, method=method, label=LABELS[method], coverage_scope=scope,
                                   n_programs=take.sum(), n_pairs=len(query), standardized_mae=scaled[:, take].mean(),
                                   native_mae=error[:, take].mean()))
            pair_rows.extend(dict(seed=seed, perturbation=pair, role=role, method=method, coverage_scope=scope,
                                  standardized_mae=score)
                             for pair, role, score in zip(query, query_role, scaled[:, take].mean(axis=1)))
    return split_rows, program_rows, pair_rows
