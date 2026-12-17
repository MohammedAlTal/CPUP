from hashlib import sha256
import json


def half_input_receipts(root):
    """Verify frozen marker membership, normalization and original split-cell archives."""
    scale = root / "results/addition_scales"
    split = root / "results/program_errors/robustness"
    registry = root / "results/shared_panel_freeze"
    paths = {
        root / "mkd/project/planning/models/half-cell-ranking-protocol.md": "e5e29b2370df0fd581e7e289da1b8722bc09991327edbcaecd684e369faca65c",
        scale / "measurement-manifest.json": "8ed2b9d024f531190672f1aa7f65bacc46e606bfb20ac5596b6bb236a14e4f2b",
        split / "manifest.json": "57b0ac2cbcfe62c4e8fb810fe9a63a1014c723a002d83a3db8bacf7213833df3",
        registry / "endpoints.csv": "a66a1c7951c3d59750577ba81f14eee91752ce6982f98adb14f2c79f151b6d5b",
    }
    for path, digest in paths.items():
        if sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError(f"Frozen release changed: {path.name}")
    original = json.loads((scale / "measurement-manifest.json").read_bytes())
    halves = json.loads((split / "manifest.json").read_bytes())
    derived = {
        scale / "program-forecasts.csv": original["output_sha256"]["program-forecasts.csv"],
        registry / "markers.csv": original["input_sha256"]["results/shared_panel_freeze/markers.csv"],
        split / "half-scores.csv": halves["output_sha256"]["half-scores.csv"],
    }
    for path, digest in derived.items():
        if sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError(f"Frozen input changed: {path.name}")
    return original, halves, {str(path.relative_to(root)): digest for path, digest in (paths | derived).items()}
