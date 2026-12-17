"""Compare the external capture panel with the shared register and fit available marker readouts."""
import argparse
import hashlib
import json
from pathlib import Path

import pandas as pd

from .held_guide_errors import held_guide_errors


def evaluate_dosage(root, source, output):
    """Check stable IDs and evaluate both curves independently within each regulator and assay arm."""
    root, source, output = Path(root), Path(source), Path(output)
    files = [source / f"GSE257547_{name}.gz" for name in ("cDNA_targeted_panel.csv", "d2n_processed_data.txt")]
    manifest = pd.read_csv(files[0], comment="#", usecols=["gene_id", "bait_id"])
    table = pd.read_csv(files[1], sep="\t", usecols=["gene.x", "guide_1", "guide_2", "cell_line",
                                                    "dosage_gene", "dosage_gene_log2FC", "avg_log2FC"])
    reference = root / "results/shared_panel_freeze"
    primary = pd.read_csv(reference / "endpoints.csv").query("role == 'primary'").program_id
    markers = pd.read_csv(reference / "markers.csv").query("program_id in @primary")
    measured = markers.assign(captured=markers.stable_gene_id.isin(set(manifest.gene_id)))
    coverage = measured.groupby("program_id").captured.agg(n_markers="size", n_captured="sum").reset_index()
    shared = measured.loc[measured.captured, ["stable_gene_id", "norman_symbol"]].drop_duplicates()
    ids = manifest.loc[manifest.gene_id.isin(shared.stable_gene_id)].copy()
    ids["symbol"] = ids.bait_id.str.split("|", regex=False).str[1]
    if set(map(tuple, ids[["gene_id", "symbol"]].drop_duplicates().values)) != set(map(tuple, shared.values)):
        raise ValueError("The capture manifest and registered marker symbols disagree.")
    use = table.loc[table["gene.x"].isin(shared.norman_symbol)].copy()
    keys = ["dosage_gene", "cell_line", "gene.x"]
    if use.duplicated(keys + ["guide_1"]).any() or not use.guide_2.eq("NTC").all():
        raise ValueError("Expected distinct guide-versus-neutral comparisons.")
    scores = []
    for (regulator, arm, gene), rows in use.groupby(keys, sort=True):
        linear, saturating = held_guide_errors(rows.dosage_gene_log2FC, rows.avg_log2FC)
        scores.append(dict(regulator=regulator, arm=arm, gene=gene, n_guides=len(rows),
                           linear_mae=linear, saturating_mae=saturating))
    output.mkdir(parents=True, exist_ok=True)
    coverage.to_csv(output / "marker-coverage.csv", index=False)
    pd.DataFrame(scores).to_csv(output / "guide-holdouts.csv", index=False, float_format="%.12g")
    (output / "sources.json").write_text(json.dumps({
        "accession": "GSE257547", "gene_readouts_in_processed_table": int(table["gene.x"].nunique()),
        "captured_human_ids": int(manifest.loc[manifest.gene_id.str.startswith("ENSG"),"gene_id"].nunique()),
        "overlapping_genes": sorted(shared.norman_symbol), "source_sha256": {
            f.name: hashlib.sha256(f.read_bytes()).hexdigest() for f in files}}, indent=2) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", type=Path, default=Path.cwd())
    p.add_argument("--source", type=Path, required=True)
    p.add_argument("--output", type=Path, default=Path("results/external_dosage"))
    args = p.parse_args()
    evaluate_dosage(args.root, args.source, args.output)
