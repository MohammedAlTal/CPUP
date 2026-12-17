"""Check measured panels against source annotations, cell and pair registers; describe score reproducibility."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr


def audit_assays(root, output):
    """Independently rematch selected genes and exact RNA cell budgets, then compare the two measured halves."""
    inputs = root / "results/rotation_inputs"
    markers = pd.read_csv(inputs / "assay-markers.csv")
    qc = pd.read_csv(root / "results/family_inputs/control-genes.csv").set_index("stable_gene_id", verify_integrity=True)
    sources = pd.read_csv(root / "data/csv/ALL_panels_validated.csv", usecols=["dataset", "family", "program", "genes"])
    anchors = pd.read_csv(root / "results/cross_panel_inputs/marker-design.csv")
    frozen = anchors.loc[anchors.panel_role.eq("hidden") & anchors.retained]
    symbols = set(markers.norman_symbol) | set(markers.wessels_symbol)
    if (len(markers) != 91 or markers.stable_gene_id.nunique() != 91 or set(markers.stable_gene_id) & set(frozen.stable_gene_id)
            or symbols & (set(frozen.norman_symbol) | set(frozen.wessels_symbol))):
        raise ValueError("An assay gene is shared or belongs to a hidden RNA measurement.")
    alternative = markers.loc[markers.source.eq("B_hallmark")]
    qc_selected = qc.loc[markers.stable_gene_id]
    if (qc_selected.perturbation_target.any() or qc_selected.filter(like="detection_fraction").min().min() < .05
            or qc_selected.filter(like="control_cpm").min().min() < 1):
        raise ValueError("Measured gene outside the shared control rule.")
    if set(alternative.stable_gene_id) & set(anchors.stable_gene_id):
        raise ValueError("An alternative assay reuses a primary anchor.")
    if markers.groupby(["panel", "score_index"]).size().unstack().ne([9,4]).any().any():
        raise ValueError("An assay has the wrong marker budget.")
    full_ids = set(anchors.stable_gene_id)
    used_symbols = set(anchors.norman_symbol) | set(anchors.wessels_symbol)
    eligible = qc.loc[qc.eligible & ~qc.perturbation_target & ~qc.index.isin(full_ids)]
    eligible = eligible.assign(min_detection=eligible.filter(like="detection_fraction").min(axis=1),
                               min_cpm=eligible.filter(like="control_cpm").min(axis=1))
    for (panel, program), group in alternative.groupby(["panel", "program"], sort=False):
        available = eligible.loc[~eligible.norman_symbol.isin(used_symbols) & ~eligible.wessels_symbol.isin(used_symbols)]
        for screen in ["norman","wessels"]:
            rows = sources.loc[sources.dataset.eq(screen) & sources.family.eq("B_hallmark") & sources.program.eq(program)]
            if len(rows) != 1:
                raise ValueError("Missing source annotation.")
            gene_symbols = set(rows.genes.item().split(";"))
            available = available.loc[available[screen + "_symbol"].isin(gene_symbols)]
        ordered = available.reset_index().sort_values(["min_detection", "min_cpm", "stable_gene_id"],
                                                      ascending=[False, False, True])
        chosen = group.sort_values("marker_rank").stable_gene_id.to_numpy()
        np.testing.assert_array_equal(ordered.stable_gene_id.to_numpy()[:len(chosen)], chosen)
        if len(ordered) != group.eligible_before_selection.iloc[0]:
            raise ValueError(f"Candidate gene count changed for {panel} / {program}.")
        used_symbols.update(group.norman_symbol)
        used_symbols.update(group.wessels_symbol)
    records, certificates = [], {}
    for screen, n in [("norman",104), ("wessels",136)]:
        pairsfile = root / "results" / ("pair_split" if screen == "norman" else "wessels_freeze") / "pairs.csv"
        pairs = pd.read_csv(pairsfile)
        if screen == "norman":
            pairs = pairs.loc[pairs.split.eq("development") & pairs.eligible]
        pairs = pairs.assign(pair_id=pairs.target_a + "+" + pairs.target_b).set_index("pair_id", verify_integrity=True)
        old_dir = root / "results/cross_panel_inputs"
        with np.load(inputs/f"{screen}.npz") as new, np.load(old_dir/f"{screen}.npz") as old:
            if len(pairs) != n or set(pairs.index) != set(new["pair_ids"]):
                raise ValueError("Measured outcomes differ from the permitted cohort.")
            for k in ["targets", "target_a", "target_b", "folds", "pair_ids"]:
                np.testing.assert_array_equal(new[k], old[k])
            np.testing.assert_array_equal(pairs.loc[new["pair_ids"]].n_cells, new["half_double_cells"].sum(axis=0))
            np.testing.assert_array_equal(pairs.loc[new["pair_ids"]].development_fold.astype(int), new["folds"])
            np.testing.assert_array_equal(new["half_double_cells"], old["half_double_cells"][0])
            pos = pd.Index(old["programs"]).get_indexer(old["centers"])
            np.testing.assert_allclose(new["half_double"][:,:,0,:], np.take(old["half_double"][0],pos,axis=-1), atol=1e-12,rtol=0)
            for kind in ["full_single","half_single"]:
                np.testing.assert_allclose(new[kind][...,0,:], np.take(old[kind],pos,axis=-1),atol=1e-12,rtol=0)
            half = new["half_double"]
            for i, panel in enumerate(new["panels"]):
                for j, program in enumerate(new["score_names"][i]):
                    x, y = half[:, :, i, j]
                    genes = markers.loc[markers.panel.eq(panel) & markers.score_index.eq(j)]
                    records.append(dict(dataset=screen, panel=panel, score_index=j, program=program, n_pairs=n,
                                        n_markers=len(genes), min_gene_detection=genes[screen+"_detection_fraction"].min(),
                                        median_gene_detection=genes[screen+"_detection_fraction"].median(),
                                        half_spearman=spearmanr(x,y).statistic, half_pearson=np.corrcoef(x,y)[0,1],
                                        half_native_mae=np.mean(np.abs(x-y))))
        audit = pd.read_csv(inputs / f"{screen}-cell-audit.csv")
        earlier = pd.read_csv(old_dir / f"{screen}-partitions.csv")
        matched = earlier.loc[earlier.view.eq("half") & earlier.seed.eq(audit.seed.iloc[0])]
        pd.testing.assert_frame_equal(audit.reset_index(drop=True), matched.reset_index(drop=True))
        certificates[screen] = dict(n_whitelisted_pairs=n, n_barcode_groups_verified=len(audit),
                                    mean_cells_per_half=audit.loc[audit.role.eq("development")]["count"].sum()/(2*n),
                                    registered_pair_metadata_sha256=sha256(pairsfile.read_bytes()).hexdigest())
    output.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(records).to_csv(output/"assay-repeatability.csv", index=False, float_format="%.12g")
    certificate = dict(total_assays=markers.panel.nunique(), distinct_markers=len(markers), n_alternative_markers=len(alternative),
                       n_hidden_programs=frozen.program_id.nunique(), n_hidden_marker_ids=frozen.stable_gene_id.nunique(),
                       hidden_marker_intersection=0, shared_between_assays=0, native_rna_screens=certificates)
    (output/"measurement-audit.json").write_text(json.dumps(certificate, indent=2)+"\n")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--root", type=Path, default=Path.cwd())
    cli.add_argument("--output-dir", type=Path)
    args = cli.parse_args()
    audit_assays(args.root, args.output_dir or args.root / "results/rotation_inputs")
