import numpy as np


def paired_guide_summary(pair_errors, weights):
    """Estimate both panel gains and their design interaction by resampling the same whole pairs."""
    scores, contrasts = [], []
    for model in ("ridge", "ensemble"):
        advantage = {}
        gains = {}
        for design in ("mixed", "opposite"):
            block = pair_errors.loc[pair_errors.design.eq(design)]
            loss = block.pivot(index="pair_id", columns="assay", values=model).sort_index()
            if len(loss) != weights.shape[1] or loss.isna().any().any():
                raise ValueError("Incomplete paired losses.")
            for assay in ("original", "cell_cycle"):
                for family in ("common_parents", "candidate_parents"):
                    if family == "common_parents":
                        parent, measured = loss.none, loss[assay]
                    else:
                        restricted = block.loc[block.assay.eq(assay)].set_index("pair_id").loc[loss.index]
                        parent, measured = restricted["matched_"+model+"_singles"], restricted["matched_"+model+"_measured"]
                    delta = parent-measured
                    ci = np.quantile(weights @ delta.to_numpy()/len(loss), [.025, .975])
                    scores.append(dict(model=model, design=design, assay=assay, parent_features=family,
                                       n_pairs=len(loss), parent_mae=parent.mean(), measured_mae=measured.mean(),
                                       absolute_gain=delta.mean(), percent_gain=100*delta.mean()/parent.mean(),
                                       ci_low=ci[0], ci_high=ci[1], pairs_improved=int(delta.gt(0).sum())))
                    if family == "common_parents":
                        gains[(design, assay)] = delta
            advantage[design] = loss.original - loss.cell_cycle
        effects = {"panels_mixed": advantage["mixed"], "panels_opposite": advantage["opposite"],
                   "mixed_minus_opposite": advantage["mixed"] - advantage["opposite"]}
        for assay in ("original", "cell_cycle"):
            effects[assay+"_gain_attenuation"] = gains[("mixed",assay)] - gains[("opposite",assay)]
        for label, delta in effects.items():
            ci = np.quantile(weights @ delta.to_numpy()/len(delta), [.025, .975])
            contrasts.append(dict(model=model, comparison=label, n_pairs=len(delta), absolute_gain=delta.mean(),
                                  ci_low=ci[0], ci_high=ci[1], pairs_positive=int(delta.gt(0).sum())))
    return scores, contrasts
