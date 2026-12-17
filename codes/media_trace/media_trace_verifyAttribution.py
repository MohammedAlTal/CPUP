import numpy as np
import pandas as pd


def verify_attribution(source, review):
    """Rebuild observed-minus-expected marker contributions and explicitly average each reduced panel."""
    marker = pd.read_csv(source / "marker-contributions.csv", float_precision="round_trip")
    offset = .05
    log_sum = (np.log2(marker.single_a_cpm + offset) - np.log2(marker.single_a_reference_cpm + offset) +
               np.log2(marker.single_b_cpm + offset) - np.log2(marker.single_b_reference_cpm + offset))
    log_level = (marker.double_reference_cpm + offset) * np.exp2(log_sum) - offset
    linear_level = (marker.double_reference_cpm + marker.single_a_cpm - marker.single_a_reference_cpm +
                    marker.single_b_cpm - marker.single_b_reference_cpm)
    expected = np.maximum(0, np.where(marker.rule.eq("log"), log_level, linear_level))
    log_delta = np.log2(marker.observed_cpm + offset) - np.log2(expected + offset)
    delta = np.where(marker.readout.eq("log"), log_delta, marker.observed_cpm - expected)
    np.testing.assert_allclose(expected, marker.expected_cpm, rtol=1e-11, atol=1e-10)
    np.testing.assert_allclose(delta * marker.weight, marker.weighted_native, rtol=1e-11, atol=1e-10)

    view = ["pair_id", "program_id", "assignment", "guide_order", "parent_half"]
    records = []
    for identity, part in marker.groupby(view):
        sign = 1 if part.full_direction.iloc[0] == "above" else -1
        measurement = part.pivot(index="stable_gene_id", columns=["rule", "readout"], values="marker_residual")
        weights = part.groupby("stable_gene_id").weight.first().loc[measurement.index].to_numpy()
        terms = part.groupby(["rule", "readout"])[["scale", "cutoff"]].first().reindex(measurement.columns)
        for i, gene in enumerate(measurement.index):
            keep = np.arange(len(weights)) != i
            residual = np.average(measurement.to_numpy()[keep], weights=weights[keep], axis=0)
            ratio = np.min(sign * residual / (terms.scale * terms.cutoff).to_numpy())
            records.append((*identity, gene, ratio))
    cols = [*view, "stable_gene_id"]
    brute = pd.DataFrame(records, columns=[*cols, "margin"]).set_index(cols).sort_index()
    reported = pd.read_csv(review / "marker-omissions.csv").set_index(cols).sort_index()
    pd.testing.assert_index_equal(brute.index, reported.index)
    np.testing.assert_allclose(brute.margin, reported.omission_min_ratio, rtol=1e-11, atol=1e-11)
    return f"Verified {len(marker):,} marker contributions and {len(brute):,} single-marker omissions."
