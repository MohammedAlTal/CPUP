"""Score published forecasts and two fixed CPUP predictors on the frozen Norman programs."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

from bench_score_freezeProgramProfiles import freeze_program_profiles
from bench_score_scoreProgramSplit import score_program_split


def compare_program_methods(root, output, archive_dir=None):
    """Project authoritative profiles if requested, then run the matched five-split evaluation."""
    root = Path(root).resolve()
    output = Path(output).resolve()
    output.mkdir(parents=True, exist_ok=True)
    compact_name = "bench_score_programProfiles.npz"
    compact = root / "stats/bench_score" / compact_name
    if archive_dir is not None:
        compact = output / compact_name
        freeze_program_profiles(root, Path(archive_dir).resolve(), compact)
    with np.load(compact, allow_pickle=False) as archive:
        markers = pd.DataFrame({k: archive[a] for k, a in {
            "program_id": "marker_program", "stable_gene_id": "marker_id", "norman_symbol": "marker_symbol",
            "archive_symbol": "archive_symbol", "match_type": "match_type", "in_archive": "in_archive",
            "training_signal": "training_signal", "variable_in_all_conditions": "variable_anywhere",
            "nonzero_in_any_condition": "nonzero_truth"}.items()})
        coverage = (markers.assign(exact=markers.match_type.eq("exact"), aliases=markers.match_type.eq("HGNC previous symbol"))
                    .groupby("program_id", as_index=False).agg(n_frozen=("in_archive", "size"), n_available=("in_archive", "sum"),
                                                             n_exact=("exact", "sum"), n_verified_aliases=("aliases", "sum"),
                         n_variable_train=("training_signal", "sum"), n_variable_anywhere=("variable_in_all_conditions", "sum"),
                         n_nonzero_somewhere=("nonzero_in_any_condition", "sum")))
        coverage["n_missing"] = coverage.n_frozen - coverage.n_available
        complete = coverage.set_index("program_id").loc[archive["programs"], "n_missing"].eq(0).to_numpy()
        if not complete.any() or coverage.n_available.min() < 4:
            raise ValueError("At least one intact program and four recovered markers per scored program are required.")
        all_variable = coverage.set_index("program_id").loc[archive["programs"]]
        all_variable = (all_variable.n_frozen == all_variable.n_variable_train).to_numpy()
        reference = pd.DataFrame(archive["1_ground_truth"], index=archive["1_condition"])
        split_rows, program_rows, pair_rows = [], [], []
        for seed in range(1, 6):
            np.testing.assert_array_equal(reference.loc[archive[f"{seed}_condition"]].to_numpy(), archive[f"{seed}_ground_truth"])
            splits, programs, pairs = score_program_split(archive, seed, complete, all_variable)
            split_rows.extend(splits)
            program_rows.extend(programs)
            pair_rows.extend(pairs)
    split = pd.DataFrame(split_rows)
    per_program = pd.DataFrame(program_rows)
    pairs = pd.DataFrame(pair_rows)
    ranked = split.groupby(["coverage_scope", "method", "label"], as_index=False).agg(
        n_programs=("n_programs", "first"), n_splits=("seed", "size"), n_evaluations=("n_pairs", "sum"),
        standardized_mae=("standardized_mae", "mean"), native_mae=("native_mae", "mean"))
    ranked["n_unique_pairs"] = pairs.perturbation.nunique()
    ranked["rank"] = ranked.groupby("coverage_scope").standardized_mae.rank(method="min").astype(int)
    indexed = pairs.pivot(index=["coverage_scope", "perturbation", "seed"], columns="method", values="standardized_mae")
    contrasts = []
    for scope, data in indexed.groupby(level="coverage_scope"):
        # Draw unique pair identities, retaining all original split rows for each sampled pair.
        counts = data.groupby(level="perturbation").size().to_numpy()
        samples = np.random.default_rng(4480).multinomial(len(counts), np.ones(len(counts)) / len(counts), size=4000)
        for comparator in ("additive_model", "cpup_calibrated_sum"):
            gain = data.rsub(data[comparator], axis=0)
            summed = gain.groupby(level="perturbation").sum()
            resampled = (samples @ summed.to_numpy()) / (samples @ counts)[:, None]
            for j, method in enumerate(summed):
                lower, upper = np.quantile(resampled[:, j], [.025, .975])
                contrasts.append(dict(coverage_scope=scope, method=method, comparator=comparator,
                                      gain=gain[method].mean(), lower_95=lower, upper_95=upper))
    contrasts = pd.DataFrame(contrasts)
    gain = contrasts.query("comparator == 'additive_model'").drop(columns="comparator")
    ranked = ranked.merge(gain.rename(columns={"gain": "gain_over_addition", "lower_95": "gain_lower_95",
                                              "upper_95": "gain_upper_95"}),
                          on=["coverage_scope", "method"], validate="one_to_one")
    by_program = per_program.groupby(["method", "label", "program_id"], as_index=False).agg(
        n_splits=("seed", "size"), n_evaluations=("n_pairs", "sum"), standardized_mae=("standardized_mae", "mean"),
        native_mae=("native_mae", "mean"), single_scale=("single_scale", "first"),
        control_single_variable=("control_single_variable", "all"), heldout_variable_all_five=("heldout_variable", "all"))
    by_program["rank_within_program"] = by_program.groupby("program_id").standardized_mae.rank(method="min").astype(int)
    tables = {"programMarkerMapping": markers, "programCoverage": coverage,
              "programRanking": ranked.sort_values(["coverage_scope", "rank"]), "programSplits": split, "programContrasts": contrasts,
              "programScores": by_program.sort_values(["program_id", "rank_within_program"])}
    for name, table in tables.items():
        table.to_csv(output / f"bench_score_{name}.csv", index=False, float_format="%.12g")
    public_receipt = json.loads((root / "stats/bench_score/bench_score_archiveAudit.json").read_text())
    distinct = markers.drop_duplicates("stable_gene_id")
    audit = {
        "source_article": public_receipt["source"], "public_archive": public_receipt["archive"],
        "public_rds_sha256": {k: v for k, v in public_receipt["original_sha256"].items() if k.endswith(".RDS")},
        "hgnc_snapshot": "https://storage.googleapis.com/public-download-files/hgnc/archive/archive/quarterly/tsv/hgnc_complete_set_2025-10-07.tsv",
        "hgnc_snapshot_sha256": "30c2a235934e0f2ec579cb5a7158b8df0091a6674793341d08b8ea9e42e797e5",
        "projected_profile_sha256": hashlib.sha256(compact.read_bytes()).hexdigest(),
        "frozen_memberships_sha256": hashlib.sha256((root / "stats/panel_fixed/panel_fixed_markers.csv").read_bytes()).hexdigest(),
        "endpoint_freeze_sha256": hashlib.sha256((root / "stats/panel_fixed/panel_fixed_endpoints.csv").read_bytes()).hexdigest(),
        "previous_symbol_crosswalk_sha256": hashlib.sha256((root / "stats/bench_score/bench_score_programAliases.csv").read_bytes()).hexdigest(),
        "projection": "Equal-weight arithmetic mean of the matched markers in the published expression profile, minus the same mean in the published control.",
        "selection": "No expression column imputed. The two sensitivity sets use only controls and the 100 training singles. Full-cohort variability is a retrospective coverage diagnostic.",
        "native_metric": "Absolute difference between the forecast and observed program shift in the authors' processed expression units.",
        "primary_metric": "Absolute program error divided by RMS program shift among the 100 training singles (minimum 0.05), averaged equally across programs and scored pair-split rows.",
        "fit": "62 training doubles in each of the five original splits; standardized residual ridge with unpenalized intercept, fixed ridge penalty 0.1.",
        "comparison": "Eight methods read from stored predictions; the ninth author comparator, no change, reconstructed exactly from the observed control. Two CPUP program models fitted separately per split.",
        "uncertainty": "4000 bootstrap resamples of unique unordered perturbation pairs, retaining split appearances; positive gain favors the named method. Fixed forecasts and shared parents limit independence.",
        "original_frozen_programs": len(coverage), "memberships": len(markers), "unique_genes": len(distinct),
        "unique_hgnc_previous_symbols": int(distinct.match_type.eq("HGNC previous symbol").sum()),
        "unique_genes_variable_in_controls_and_singles": int(distinct.training_signal.sum()),
        "unique_genes_zero_across_all_public_conditions": int((~distinct.nonzero_in_any_condition).sum()),
        "n_unique_test_pairs": int(pairs.perturbation.nunique())}
    (output / "bench_score_programAudit.json").write_text(json.dumps(audit, indent=2) + "\n")
    return ranked


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[2], help="CPUP checkout")
    parser.add_argument("--archive-dir", type=Path, help="Directory containing the two published RDS archives; rebuild the compact profiles")
    parser.add_argument("--output", type=Path, help="Write scores here (defaults to stats/bench_score)")
    args = parser.parse_args()
    result = compare_program_methods(args.root, args.output or args.root / "stats/bench_score", args.archive_dir)
    print(result.sort_values(["coverage_scope", "rank"])[["coverage_scope", "rank", "label", "standardized_mae"]].to_string(index=False))
