import hashlib
from pathlib import Path


MODELS = ("zero", "addition", "calibrated_addition", "ridge", "equal_blend",
          "shared_blend", "program_blend", "repeatability_blend")
PRIMARY = ("g1s_replication", "mhci_loading", "glycolytic_enzymes", "erythroid_output")
FROZEN_INPUTS = {
    "results/development_addition/development-addition.csv": "1f4f41cdcd15d746361c93d162f12c20a14b3199e9db72839ebcbaf3c0f03d55",
    "results/pair_split/pairs.csv": "fe490d631cd554bb6b6f3ac3565550753de28a14f8f4cbf04114c7beee72ef7e",
    "results/development_addition/single-score-scales.csv": "823e492e381c47eddda2d02d354e1b8af409ed69fa35a4bba9d2a2406e417be1",
    "results/single_responses/half-scores.csv": "b82f029064572d155c1ca5e98da02921c8683a3d3d5992ce2281b1ce9d379fd6",
    "results/development_addition/locked-test-addition.csv": "e571d9c376cba2f982f6320755a55ac523a1e7c7215b44d3d3698bdced9ef9b1",
    "mkd/evaluation/v1-amendment.md": "82ba3a1e6cf06dce2b9c7cd69af14753090e3885fffa2cfbbb1e74e86ca5becf",
}


def v1_release_files(directory: Path) -> dict[str, str]:
    """Hash every release artifact except the directory's own manifest."""
    return {
        path.relative_to(directory).as_posix(): hashlib.sha256(path.read_bytes()).hexdigest()
        for path in sorted(directory.rglob("*")) if path.is_file() and path != directory / "manifest.json"
    }
