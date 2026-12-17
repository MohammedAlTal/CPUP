import numpy as np
import pandas as pd


def transfer_contrasts(rows, weights, parents, group):
    """Compare the two panels against parent-only, local training, and addition on paired destination outcomes."""
    assays = {assay: sub.set_index("pair_id", verify_integrity=True).sort_index()
              for assay, sub in rows.groupby("assay")}
    n = len(assays["none"])
    reports, contrasts, omitted = [], [], []
    for model in ("ridge", "ensemble"):
        local = "local_"+model
        baseline = assays["none"]
        effects = {}
        for assay in ("original", "cell_cycle"):
            data = assays[assay]
            pd.testing.assert_index_equal(baseline.index, data.index)
            for name in ("calibrated_sum", "addition"):
                np.testing.assert_allclose(baseline[name], data[name], atol=1e-9)
            gained = baseline[model] - data[model]
            excess = data[model] - data[local]
            reports.append(dict(endpoint_group=group, model=model, assay=assay, n_pairs=n,
                                transfer_parent_mae=baseline[model].mean(), transfer_measured_mae=data[model].mean(),
                                local_parent_mae=baseline[local].mean(), local_measured_mae=data[local].mean(),
                                addition_mae=data.addition.mean(), calibrated_sum_mae=data.calibrated_sum.mean(),
                                panel_gain_pct=100*gained.mean()/baseline[model].mean(),
                                local_excess_pct=100*excess.mean()/data[local].mean(),
                                gain_vs_addition_pct=100*(1-data[model].mean()/data.addition.mean()),
                                mean_signed_error=data[model+"_bias"].mean()))
            effects[(assay,"gain_over_transfer_parents")] = gained
            effects[(assay,"excess_over_local_measured")] = excess
            effects[(assay,"gain_over_addition")] = data.addition - data[model]
            effects[(assay,"gain_over_calibrated_sum")] = data.calibrated_sum - data[model]
        effects[("both","cell_cycle_advantage")] = assays["original"][model] - assays["cell_cycle"][model]
        effects[("both","local_cell_cycle_advantage")] = assays["original"][local] - assays["cell_cycle"][local]
        for (assay, label), delta in effects.items():
            lo, hi = np.quantile(weights @ delta.to_numpy()/n, [.025,.975])
            contrasts.append(dict(endpoint_group=group, model=model, assay=assay, comparison=label,
                                  estimate=delta.mean(), ci_low=lo, ci_high=hi, n_pairs=n,
                                  pairs_positive=int(delta.gt(1e-12).sum())))
            if group == "All hidden programs":
                meta = parents.loc[delta.index]
                for gene in sorted(set(meta.target_a) | set(meta.target_b)):
                    kept = delta.loc[meta.target_a.ne(gene) & meta.target_b.ne(gene)]
                    omitted.append(dict(model=model, assay=assay, comparison=label,
                                        omitted_parent=gene, n_remaining=len(kept), estimate=kept.mean()))
    return reports, contrasts, omitted
