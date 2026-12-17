"""Fit the prespecified nested shallow-tree correction on the frozen Norman development measurements."""
import argparse
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import sklearn

from .development_inputs import INPUT_HASHES, development_inputs
from .fit_residual_tree import MIN_LEAF, SEED, TREE_FEATURES
from .nested_predictions import nested_predictions


def main():
    """Verify the prespecified protocol, rotate the folds, replay the baseline and save the fit tables."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--output-dir", type=Path)
    args = parser.parse_args()
    protocol = args.root / "mkd/project/planning/models/shallow-tree-protocol.md"
    protocol_hash = hashlib.sha256(protocol.read_bytes()).hexdigest()
    if protocol_hash != "7ffaf224f50f3e2fe8c8b78e9220f84f3471b250980272072db71370545e829d":
        raise ValueError("The prospective shallow-tree protocol changed.")
    rows, reference = development_inputs(args.root)
    tables = nested_predictions(rows)
    calibrated = tables["oof-predictions.csv"].set_index(["pair_id", "program_id"], verify_integrity=True).calibrated
    if not calibrated.index.equals(reference.index):
        raise ValueError("Fit coverage differs from the archived calibrated sum.")
    np.testing.assert_allclose(calibrated, reference, atol=1e-10, rtol=0)
    output = args.output_dir or args.root / "results/program_nonlinear"
    output.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output) as tmp:
        stage = Path(tmp)
        for name, table in tables.items():
            table.to_csv(stage / name, index=False, float_format="%.17g")
        receipt = {"protocol_sha256": protocol_hash, "protocol_commit": "30aa2d61a70276afa6e6e966a9bd04bedbcf958f",
                   "ablation_input_sha256": INPUT_HASHES, "sklearn_version": sklearn.__version__,
                   "tree_features": TREE_FEATURES, "min_samples_leaf": MIN_LEAF, "tree_seed": SEED,
                   "depth_options": [1, 2], "outer_folds": 5, "inner_folds": 4,
                   "development_pairs": rows.pair_id.nunique(),
                   "endpoint_counts": rows.groupby("role").program_id.nunique().to_dict(),
                   "calibrated_oof_max_difference": float((calibrated - reference).abs().max()),
                   "output_sha256": {name: hashlib.sha256((stage / name).read_bytes()).hexdigest() for name in tables}}
        (stage / "fit-manifest.json").write_text(json.dumps(receipt, indent=2) + "\n")
        for name in [*tables, "fit-manifest.json"]:
            (stage / name).replace(output / name)
    print(f"Wrote {len(calibrated)} Norman pair-program forecasts to {output}.")


if __name__ == "__main__":
    main()
