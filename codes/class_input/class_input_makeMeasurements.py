"""Publish the filtered five-family panel scores and fixed 32-program reference scores."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from .panel_register import panel_register
from .project_scores import project_scores


def make_measurements(root, cache, output):
    """Combine gene-level development measurements with the registry and store compact reproducible arrays."""
    qc = pd.read_csv(output / "control-genes.csv")
    nmf = pd.read_csv(output / "source/s-control-nmf.csv", usecols=["dataset", "family", "program", "genes"])
    register, members = panel_register(root, qc, nmf)
    register.to_csv(output / "panel-eligibility.csv", index=False)
    for screen in ["norman", "wessels"]:
        selections = members.loc[members.dataset.eq(screen)].drop(columns="dataset")
        selections.to_csv(output / (screen + "-memberships.csv"), index=False, float_format="%.17g")
        own = selections.loc[selections.role.eq("family")]
        masked = own.loc[own.masked_input].copy()
        masked["weight"] = 1 / masked.groupby("program").program.transform("size")
        sets = {"anchor": selections.loc[selections.role.eq("anchor")], "panel": own, "masked": masked}
        with np.load(cache / (screen + ".npz"), allow_pickle=False) as raw:
            out = {name: raw[name] for name in ["targets", "target_a", "target_b", "folds", "test_target_a", "test_target_b"]}
            genes, singles, doubles = raw["genes"], raw["single"], raw["double"]
            for key, block in sets.items():
                column_ids = block.drop_duplicates("program").set_index("program").sort_index()
                ids = column_ids.index.to_numpy(dtype=str)
                scores = project_scores(singles, genes, block, ids)
                out["full_" + key] = scores[0]
                out["half_" + key] = scores[1:].reshape(10, 2, *scores.shape[1:])
                if key != "masked":
                    out["dev_" + key] = project_scores(doubles, genes, block, ids)
                if key != "anchor":
                    prefix = "masked_" if key == "masked" else ""
                    out[prefix + "families"] = column_ids.family.to_numpy(dtype=str)
                    out[prefix + "panel_ids"] = ids
                else:
                    out["anchor_ids"] = ids
        if screen == "norman":
            ref = pd.read_csv(root / "results/program_ablation/measurements.csv").query("role == 'primary'").copy()
            ref["raw"] = ref.observed * ref.scale
        else:
            ref = pd.read_csv(root / "results/knockdown_replication/full-residuals.csv.gz",
                              usecols=["pair_id", "program_id", "observed_log"]).rename(columns={"observed_log": "raw"})
        pair_ids = [a + "+" + b for a, b in zip(out["target_a"], out["target_b"])]
        expected = ref.pivot(index="pair_id", columns="program_id", values="raw").loc[pair_ids, out["anchor_ids"]]
        np.testing.assert_allclose(out["dev_anchor"], expected.to_numpy(), atol=1e-12, rtol=0)
        if not all(np.isfinite(v).all() for v in out.values() if v.dtype.kind == "f"):
            raise ValueError("A panel produced a missing or nonfinite native RNA score.")
        np.savez_compressed(output / (screen + ".npz"), **out)
        print(screen, len(out["panel_ids"]), "panels,", len(out["masked_panel_ids"]), "disjoint predictors")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--gene-cache", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path)
    args = parser.parse_args()
    make_measurements(args.root, args.gene_cache, args.output_dir or args.root / "results/family_inputs")
