"""Compare marker-level addition on linear CPM and log2 RNA with the frozen Norman development data."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

from ..program_errors.development_forecasts import development_forecasts
from .extract_marker_cpm import extract_marker_cpm
from .program_scale_forecasts import program_scale_forecasts


def main():
    """Verify the development release, obtain paired marker CPM, then score both additive nulls."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--output-dir", type=Path)
    sources = parser.add_mutually_exclusive_group()
    sources.add_argument("--marker-archive", type=Path, help="Replay from the distributed condition-level marker arrays")
    sources.add_argument("--norman-h5ad", type=Path)
    args = parser.parse_args()
    root = args.root
    output = args.output_dir or root / "results/addition_scales"
    input_hashes = {
        "mkd/project/planning/models/additive-scale-protocol.md": "77b3e523ef89eaf612c6ad023df627cc3cc12c788dda807f6dc5acf95fb05aa9",
        "results/program_ablation/manifest.json": "de3051b501bb725feff5c521e9e061ed61fa69155d936baca23f4370b320c4fc",
        "results/shared_panel_freeze/markers.csv": "6f0f30e3410e425e2c5760f956dd90d4c6e898aec0f5f37abd9f58ce030aa030",
    }
    for path, expected in input_hashes.items():
        if sha256((root / path).read_bytes()).hexdigest() != expected:
            raise ValueError(f"Unexpected frozen input {path}.")
    release = json.loads((root / "results/program_ablation/manifest.json").read_text())
    original = development_forecasts(root)
    markers = pd.read_csv(root / "results/shared_panel_freeze/markers.csv")
    endpoints = pd.read_csv(root / "results/shared_panel_freeze/endpoints.csv").query("role != 'exclude'")
    pairs = original[["pair_id", "target_a", "target_b", "development_fold", "n_cells"]].drop_duplicates()
    if args.marker_archive:
        reference = json.loads((root / "results/addition_scales/measurement-manifest.json").read_text())
        if sha256(args.marker_archive.read_bytes()).hexdigest() != reference["output_sha256"]["marker-cpm.npz"]:
            raise ValueError("Marker archive differs from the distributed release.")
        with np.load(args.marker_archive, allow_pickle=False) as saved:
            archive = {name: saved[name] for name in saved.files}
    else:
        h5ad = args.norman_h5ad or root / "data/h5ad/norman_2019_raw.h5ad"
        archive = extract_marker_cpm(root, h5ad, markers, release["selected_rna"])
    forecasts, boundary = program_scale_forecasts(archive, pairs, markers, endpoints)
    keys = ["pair_id", "program_id"]
    prior = original.set_index(keys, verify_integrity=True).sort_index()
    new = forecasts.set_index(keys, verify_integrity=True).sort_index()
    meta = ["target_a", "target_b", "development_fold", "n_cells", "endpoint_label", "role"]
    pd.testing.assert_frame_equal(new[meta], prior[meta])
    comparisons = {"log_scale": prior.scale, "observed_log": prior.scale * prior.observed,
                   "unbounded_log_null_log": prior.scale * prior.addition}
    errors = {}
    for col, expected in comparisons.items():
        np.testing.assert_allclose(new[col], expected, rtol=0, atol=1e-10)
        errors[col] = float((new[col] - expected).abs().max())
    boundary_totals = []
    for role in ["primary", "sensitivity", "all"]:
        ids = endpoints.loc[endpoints.role.eq(role), "program_id"] if role != "all" else endpoints.program_id
        symbols = set(markers.loc[markers.program_id.isin(ids), "stable_gene_id"])
        scoped = boundary.loc[boundary.stable_gene_id.isin(symbols)]
        for rule in ["linear", "log"]:
            values = scoped[f"{rule}_level_cpm"]
            failed = scoped.loc[values.lt(0)]
            negative = int(len(failed))
            boundary_totals.append({"role": role, "null": rule, "n_pair_genes": len(pairs) * len(symbols),
                                    "n_negative": negative, "n_negative_pairs": int(failed.pair_id.nunique()),
                                    "n_negative_genes": int(failed.stable_gene_id.nunique()),
                                    "lowest_negative_cpm": float(values.min()) if negative else None})
    output.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output) as temporary:
        stage = Path(temporary)
        files = {"program-forecasts.csv": forecasts, "boundary-markers.csv": boundary,
                 "boundary-summary.csv": pd.DataFrame(boundary_totals)}
        for name, frame in files.items():
            frame.to_csv(stage / name, index=False, float_format="%.17g")
        np.savez_compressed(stage / "marker-cpm.npz", **archive)
        manifest = {"protocol_commit": "3b74c87d9c9fc94c61d88aef3558e30320b6e6af", "input_sha256": input_hashes,
                    "prior_normalized_measurements": "Frozen program ablation and pair-split metadata verified by development_forecasts.",
                    "selected_rna": release["selected_rna"], "offset_cpm": .05,
                    "scales": "RMS of the 105 single-activation shifts. Log scale floor 0.05; CPM scale positive, unfloored.",
                    "comparison": "Apply each null to each marker, clamp predicted CPM levels at zero, then compute the weighted average. All RNA scores are native; divide by the matching scale to compare normalized errors.",
                    "archive": "Rows are condition IDs per screen arm, columns are frozen stable gene IDs. Every observed pseudobulk CPM and matching control CPM uses the condition's library-weighted lane composition. Arrays contain development pairs, supported singles and their matched control means.",
                    "archive_checks_max_abs_difference": errors,
                    "output_sha256": {name: sha256((stage / name).read_bytes()).hexdigest()
                                      for name in [*files, "marker-cpm.npz"]}}
        (stage / "measurement-manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
        for name in [*manifest["output_sha256"], "measurement-manifest.json"]:
            (stage / name).replace(output / name)
    print(f"Measured both scales for {len(forecasts)} frozen Norman development pair-programs.")


if __name__ == "__main__":
    main()
