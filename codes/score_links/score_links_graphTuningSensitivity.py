import numpy as np
import pandas as pd

from .development_ridge_path import PENALTIES
from .ensemble_display import PRIMARY_PROGRAMS
from .ensemble_parent_features import ensemble_parent_features
from .graph_fold_paths import CANDIDATES, GRAPH_PATHS, graph_fold_paths


def graph_tuning_sensitivity(arrays, predictions, neighbors):
    """Separate neighbor choice from tuning by replaying every penalty and pre-tuned candidate."""
    targets = pd.Index(arrays["targets"])
    programs = list(PRIMARY_PROGRAMS)
    scales = predictions.groupby("panel_id").scale.first().loc[programs].to_numpy()
    single = arrays["singles"] / scales
    a, b = [targets.get_indexer(arrays[k]) for k in ("target_a", "target_b")]
    x = ensemble_parent_features(single[a], single[b])
    y = arrays["doubles"] / scales - x[:, :, 0]
    rows = []
    for fold in range(1, 6):
        held = arrays["folds"] == fold
        paths, _ = graph_fold_paths(x, y, arrays["doubles"], arrays["double_draws"], ~held, held)
        for index, penalty in enumerate(PENALTIES):
            loss = np.abs(paths[index] - y[held, :, None])
            for j, program in enumerate(programs):
                block = loss[:, j]
                tab = pd.DataFrame(block, columns=GRAPH_PATHS)
                tab["random"] = tab[list(CANDIDATES)].mean(axis=1)
                rows.append(tab.assign(rule=f"fixed_{penalty:g}", fold=fold, panel_id=program))
        subset = predictions.loc[predictions.development_fold.eq(fold)]
        selection = neighbors.loc[neighbors.holdout.eq(f"fold_{fold}") & neighbors.inner_fold.eq(0)]
        for panel, data in subset.groupby("panel_id"):
            votes = selection.loc[selection.panel_id.eq(panel)].set_index("candidate").loc[list(CANDIDATES)]
            variants = data[list(GRAPH_PATHS)].copy()
            candidates = variants[list(CANDIDATES)].to_numpy()
            for rule in ("nested", "tune_candidates_first"):
                if rule == "tune_candidates_first":
                    variants["graph"] = candidates[:, votes.selected.to_numpy()].ravel()
                    variants["weighted"] = candidates @ votes.vote_share.to_numpy()
                    variants["uniform"] = candidates.mean(axis=1)
                tab = variants.sub(data.observed_shift, axis=0).abs().div(data.scale, axis=0)
                tab["random"] = tab[list(CANDIDATES)].mean(axis=1)
                rows.append(tab.assign(rule=rule, fold=fold, panel_id=panel))
    table = pd.concat(rows, ignore_index=True).drop(columns=[*CANDIDATES, "fold"])
    table["graph_minus_random"] = table["graph"] - table["random"]
    table["weighted_minus_uniform"] = table.weighted - table.uniform
    by_program = table.groupby(["rule", "panel_id"], as_index=False).mean()
    overall = table.drop(columns="panel_id").groupby("rule", as_index=False).mean().assign(panel_id="overall")
    return pd.concat((by_program, overall), ignore_index=True)
