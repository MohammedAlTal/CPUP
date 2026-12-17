"""Review Wessels-to-Norman local adaptation for the seven cell-cycle and DNA-repair programs."""
import argparse
from pathlib import Path

import pandas as pd
from threadpoolctl import threadpool_limits

from ..cross_panel_review.endpoint_groups import endpoint_groups
from ..group_adaptation_review.paired_error_arrays import MODELS, paired_error_arrays
from .program_recovery import program_recovery


def review_cycle_adaptation(input_path, output):
    """Write program-level recovery and matched-model errors for each of the two fixed assays."""
    ids = ["source", "destination", "assay", "endpoint_group", "panel_id", "budget", "pair_id"]
    data = pd.read_csv(input_path, dtype={key: "category" for key in ids},
                       usecols=[*ids, "n_programs", "outer_fold", "draw", "n_local", *MODELS])
    group = "Cell cycle and DNA repair"
    registered = endpoint_groups().drop(index="g1s_replication")
    programs = registered.index[registered.endpoint_group.eq(group)]
    if (len(programs) != 7 or set(data.endpoint_group) != {group} or not data.n_programs.eq(1).all()
            or set(data.source) != {"wessels"} or set(data.destination) != {"norman"}
            or set(data.assay) != {"original", "cell_cycle"}):
        raise ValueError("Expected the two registered Wessels-to-Norman assays and single-program scores.")
    summaries, curves = [], []
    with threadpool_limits(limits=1):
        for assay, rows in data.groupby("assay", observed=True):
            folds, pairs, draws = paired_error_arrays(rows, "panel_id", programs)
            if len(folds) != 104:
                raise ValueError("Expected the same 104 Norman development pairs.")
            summary, curve = program_recovery(folds, programs, pairs, draws)
            for table, blocks in ((summary, summaries), (curve, curves)):
                table.insert(0, "assay", assay)
                table.insert(0, "destination", "norman")
                table.insert(0, "source", "wessels")
                blocks.append(table)
    output = Path(output)
    output.mkdir(exist_ok=True, parents=True)
    for name, blocks in (("program-recovery", summaries), ("program-curves", curves)):
        pd.concat(blocks, ignore_index=True).to_csv(output / f"{name}.csv", index=False, float_format="%.12g")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=Path("results/cycle_adaptation/program-pair-errors.csv.gz"))
    parser.add_argument("--output-dir", type=Path, default=Path("results/cycle_adaptation"))
    args = parser.parse_args()
    review_cycle_adaptation(args.input, args.output_dir)
