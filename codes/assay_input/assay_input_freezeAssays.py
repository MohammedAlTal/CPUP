"""Choose a fixed marker budget using only shared annotations and S-control measurements."""

import argparse
from pathlib import Path

import pandas as pd


ASSAYS = {
    "original": ("glycolytic_enzymes", "g1s_replication"),
    "cell_cycle": ("E2F_TARGETS", "G2M_CHECKPOINT"),
    "bioenergetics": ("OXIDATIVE_PHOSPHORYLATION", "FATTY_ACID_METABOLISM"),
    "growth": ("MYC_TARGETS_V1", "MTORC1_SIGNALING"),
    "proteostasis": ("UNFOLDED_PROTEIN_RESPONSE", "PROTEIN_SECRETION"),
    "redox_hypoxia": ("REACTIVE_OXYGEN_SPECIES_PATHWAY", "HYPOXIA"),
    "inflammatory": ("INTERFERON_ALPHA_RESPONSE", "TNFA_SIGNALING_VIA_NFKB"),
}


def freeze_assays(root, output):
    """Select nonoverlapping nine- and four-marker scores from the two-control-screen intersection."""
    inputs = root / "results/family_inputs"
    control = pd.read_csv(inputs / "control-genes.csv").set_index("stable_gene_id", verify_integrity=True)
    centers = pd.read_csv(root / "results/cross_panel_inputs/marker-design.csv")
    anchor_ids = set(centers.stable_gene_id)
    aliases = set(centers.norman_symbol) | set(centers.wessels_symbol)
    original = centers.loc[centers.panel_role.eq("observed") & centers.retained].set_index("stable_gene_id")
    good = control.loc[control.eligible & ~control.perturbation_target].copy()
    good["min_detection"] = good[["norman_detection_fraction", "wessels_detection_fraction"]].min(axis=1)
    good["min_cpm"] = good[["norman_control_cpm", "wessels_control_cpm"]].min(axis=1)
    allowed = good.index[~good.index.isin(anchor_ids) & ~good.norman_symbol.isin(aliases) & ~good.wessels_symbol.isin(aliases)]
    common = None
    for screen in ("norman", "wessels"):
        members = pd.read_csv(inputs / f"{screen}-memberships.csv")
        select = members.family.eq("B_hallmark") & members.masked_input & members.stable_gene_id.isin(allowed)
        panel = members.loc[select, ["program", "stable_gene_id"]].drop_duplicates()
        common = panel if common is None else common.merge(panel, validate="one_to_one")
    union_ids, union_symbols = set(), set()
    records = []
    for panel_name, programs in ASSAYS.items():
        for j, (program, budget) in enumerate(zip(programs, (9, 4))):
            if panel_name == "original":
                family, label = "shared_manual_v2", program
                ids = sorted(original.index[original.program_id.eq(program)])
                if len(ids) != budget:
                    raise ValueError("Original assay differs from the frozen marker weights.")
            else:
                family, label = "B_hallmark", "HALLMARK_" + program
                ids = sorted(set(common.loc[common.program.eq(label), "stable_gene_id"]) - union_ids)
            options = good.loc[ids].reset_index()
            options = options.loc[~options.norman_symbol.isin(union_symbols) & ~options.wessels_symbol.isin(union_symbols)]
            options = options.sort_values(["min_detection", "min_cpm", "stable_gene_id"], ascending=[False, False, True])
            selected = options.head(budget).copy()
            if len(selected) != budget:
                raise ValueError(f"Fewer than {budget} shared markers are available in {label}.")
            ids = set(selected.stable_gene_id)
            symbols = set(selected.norman_symbol) | set(selected.wessels_symbol)
            if ids & union_ids or symbols & union_symbols:
                raise ValueError("Assay readouts must be distinct across the rotation.")
            selected = selected.assign(panel=panel_name, score_index=j, source=family, program=label, weight=1/budget,
                                       eligible_before_selection=len(options), marker_rank=range(1,budget+1))
            records.append(selected)
            union_ids.update(ids)
            union_symbols.update(symbols)
    register = pd.concat(records, ignore_index=True)
    hidden = centers.loc[centers.panel_role.eq("hidden") & centers.retained]
    if (union_ids & set(hidden.stable_gene_id) or union_symbols & (set(hidden.norman_symbol) | set(hidden.wessels_symbol))
        or len(union_ids) != 13*len(ASSAYS) or not original.index.isin(union_ids).all()):
        raise ValueError("Marker union violates the frozen outcome or measurement budget.")
    output.mkdir(exist_ok=True, parents=True)
    cols = ["panel", "score_index", "source", "program", "stable_gene_id", "norman_symbol", "wessels_symbol", "weight",
            "norman_detection_fraction", "wessels_detection_fraction", "norman_control_cpm", "wessels_control_cpm",
            "min_detection", "min_cpm", "eligible_before_selection", "marker_rank"]
    register[cols].to_csv(output / "assay-markers.csv", index=False, float_format="%.17g")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--root", type=Path, default=Path.cwd())
    cli.add_argument("--output-dir", type=Path)
    args = cli.parse_args()
    freeze_assays(args.root, args.output_dir or args.root / "results/rotation_inputs")
