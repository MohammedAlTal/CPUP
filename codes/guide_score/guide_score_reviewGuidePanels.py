"""Compare the E2F and original panels under matched mixed and reciprocal Wessels guide orders."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from .pair_guide_losses import pair_guide_losses
from .paired_guide_summary import paired_guide_summary
from .validate_guide_forecasts import validate_guide_forecasts


def review_guide_panels(root, models, output):
    """Check the frozen views, estimate paired changes and export the primary and sensitivity contrasts."""
    support = pd.read_csv(root / "results/knockdown_replication/pair-support.csv")
    cohort = support.loc[support[["order_1_cells", "order_2_cells"]].min(axis=1).ge(30)].set_index("pair_id")
    n = len(cohort)
    if n != 86 or cohort.index.has_duplicates:
        raise ValueError("Expected exactly 86 distinct double knockdowns.")
    weights = np.random.default_rng(4480).multinomial(n, np.full(n, 1/n), size=4000)
    scores, contrasts, direction_records, influences, errors = [], [], [], [], []
    for study, name in [("registered_views", "predictions.csv.gz"), ("fixed_truth", "fixed-truth-predictions.csv.gz")]:
        data = pd.read_csv(models / name)
        validate_guide_forecasts(data, root, cohort, study)
        pairs, directions = pair_guide_losses(data)
        errors.append(pairs.assign(study=study))
        for group, rows in pairs.groupby("endpoint_group"):
            estimates, differences = paired_guide_summary(rows, weights)
            scores.extend(dict(study=study, endpoint_group=group, **est) for est in estimates)
            contrasts.extend(dict(study=study, endpoint_group=group, **d) for d in differences)
        for (design, direction), views in directions.groupby(["design","direction"]):
            for model in ("ridge", "ensemble"):
                vals = views.pivot(index="pair_id", columns="assay", values=model).sort_index()
                delta = vals.original-vals.cell_cycle
                low, high = np.quantile(weights @ delta.to_numpy()/n, [.025,.975])
                direction_records.append(dict(study=study, design=design, direction=direction, model=model, n_pairs=n,
                                              parent_mae=vals.none.mean(), original_mae=vals.original.mean(),
                                              cell_cycle_mae=vals.cell_cycle.mean(), panel_advantage=delta.mean(),
                                              ci_low=low, ci_high=high))
        overall = pairs.loc[pairs.endpoint_group.eq("All hidden programs")]
        for model in ("ridge", "ensemble"):
            vals = overall.pivot(index="pair_id", columns=["design","assay"], values=model)
            mixed = vals[("mixed","original")] - vals[("mixed","cell_cycle")]
            opposite = vals[("opposite","original")] - vals[("opposite","cell_cycle")]
            meta = cohort.loc[vals.index]
            for parent in sorted(set(meta.target_a) | set(meta.target_b)):
                keep = meta.target_a.ne(parent) & meta.target_b.ne(parent)
                influences.append(dict(study=study, model=model, omitted_parent=parent, n_remaining=int(keep.sum()),
                                       mixed_advantage=mixed[keep].mean(), opposite_advantage=opposite[keep].mean(),
                                       attenuation=(mixed-opposite)[keep].mean()))
    score_table, contrast_table = pd.DataFrame(scores), pd.DataFrame(contrasts)
    primary = "study == 'registered_views' and endpoint_group == 'All hidden programs'"
    outputs = {"scores":score_table.query(primary+" and parent_features == 'common_parents'"),
               "contrasts":contrast_table.query(primary), "all-scores":score_table, "all-contrasts":contrast_table,
               "guide-directions":pd.DataFrame(direction_records), "parent-omission":pd.DataFrame(influences)}
    output.mkdir(exist_ok=True, parents=True)
    for title, table in outputs.items():
        table.to_csv(output / (title+".csv"), index=False, float_format="%.12g")
    pd.concat(errors, ignore_index=True).to_csv(output/"pair-errors.csv.gz", index=False, float_format="%.12g",
                                                compression={"method":"gzip","mtime":0})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--models", type=Path)
    parser.add_argument("--output-dir", type=Path)
    args = parser.parse_args()
    review_guide_panels(args.root, args.models or args.root/"results/guide_panel_models",
                        args.output_dir or args.root/"results/guide_panel_review")
