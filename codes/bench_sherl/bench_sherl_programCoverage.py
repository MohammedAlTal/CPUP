"""Audit coverage of frozen program markers in SHERLOCK's published Norman gene set."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd


def program_coverage(root: Path, source_h5ad: Path | None = None) -> pd.DataFrame:
    """Intersect released genes with primary markers, checking verified aliases by stable ID."""
    inputs = root / "stats/panel_fixed"
    endpoints = pd.read_csv(inputs / "panel_fixed_endpoints.csv")
    primary = endpoints.loc[endpoints.role == "primary", ["program_id", "marker_count"]]
    markers = pd.read_csv(inputs / "panel_fixed_markers.csv").merge(primary, on="program_id", validate="many_to_one")
    if markers.duplicated(["program_id", "stable_gene_id"]).any():
        raise ValueError("A program contains duplicate stable gene identifiers.")

    with np.load(root / "stats/bench_sherl/bench_sherl_profiles.npz") as profiles:
        decoder_genes = set(profiles["genes"])
    aliases = pd.read_csv(root / "input/panel_fixed/panel_fixed_aliasEvidence.csv")
    verified = aliases.loc[aliases.previous_symbol_verified, ["stable_gene_id", "norman_symbol", "approved_symbol"]]
    markers = markers.merge(verified, on=["stable_gene_id", "norman_symbol"], how="left", validate="many_to_one")
    matches = markers.norman_symbol.isin(decoder_genes) | markers.approved_symbol.isin(decoder_genes)

    if source_h5ad is not None:
        import h5py

        with h5py.File(source_h5ad, "r") as data:
            ids = data["var/index"].asstr()[:]
            symbols = data["var/gene_symbols"].asstr()[:]
        decoded_ids = set(ids[np.isin(symbols, list(decoder_genes))])
        if not markers.stable_gene_id.isin(ids).all() or not matches.equals(markers.stable_gene_id.isin(decoded_ids)):
            raise ValueError("The source Ensembl IDs disagree with the frozen symbol and alias matches.")

    records = []
    for program, group in markers.assign(covered=matches).groupby("program_id", sort=True):
        total = len(group)
        if not group.marker_count.eq(total).all():
            raise ValueError(f"Marker count differs from the frozen definition for {program}.")
        covered = int(group.covered.sum())
        missing = sorted(group.loc[~group.covered, "norman_symbol"])
        records.append({"program_id": program, "frozen_markers": total, "decoder_markers": covered,
                        "complete": covered == total, "at_least_four": covered >= 4,
                        "missing_norman_symbols": ";".join(missing)})
    return pd.DataFrame(records)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[2], help="CPUP checkout")
    parser.add_argument("--source-h5ad", type=Path, help="Optional official Norman_2019.h5ad to verify symbols by Ensembl ID")
    parser.add_argument("--output", type=Path, help="CSV destination (defaults to the released SHERLOCK results directory)")
    args = parser.parse_args()
    output = args.output or args.root / "stats/bench_sherl/bench_sherl_programCoverage.csv"
    program_coverage(args.root, args.source_h5ad).to_csv(output, index=False)
