from hashlib import file_digest


def measurement_sources(root, source, geo):
    """Check the expression files, feature annotation, control assignments and panel identities."""
    expected = {
        source: "5da0485aed81b23bda57b4a7b4510a394682d54911416db89b4846ff6dd34732",
        geo: "0e13c092c8128cd71406ce24c6d92a662651125cbbd886fd5af038eec86c199f",
        root / "mkd/project/planning/external/wessels-rank-link-protocol.md":
            "179bdb837b6a2a10bdd257a5dcca65708dcdc2dc7628a3a5ec90c9057544ca4d",
        root / "results/shared_panel_freeze/endpoints.csv":
            "a66a1c7951c3d59750577ba81f14eee91752ce6982f98adb14f2c79f151b6d5b",
        root / "results/shared_panel_freeze/markers.csv":
            "6f0f30e3410e425e2c5760f956dd90d4c6e898aec0f5f37abd9f58ce030aa030",
        root / "results/wessels_freeze/pairs.csv":
            "f7377a30ea2a9e571dea0284e0708fb950b6843c7e6aaed07fd069d68326b0b3",
        root / "results/wessels_singles/control-roles.csv":
            "44db5f8130e8bbbf2f248b6212b560820014e199c47223926886bbebaa1808de",
    }
    for path, checksum in expected.items():
        with path.open("rb") as f:
            if file_digest(f, "sha256").hexdigest() != checksum:
                raise ValueError(f"Unexpected checksum for the frozen source {path.name}.")
    return {str(path.relative_to(root)) if path.is_relative_to(root) else path.name: h for path, h in expected.items()}
