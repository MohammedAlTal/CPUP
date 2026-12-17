import errno
import hashlib
import json
import platform
from importlib.metadata import version
from pathlib import Path
from tempfile import TemporaryDirectory

import matplotlib

from .norman_pair_split import norman_pair_split
from .plot_pair_split_targets import plot_pair_split_targets
from .response_figure_style import FIGURE_STYLE


def freeze_pair_split(data_dir: Path, output_dir: Path, chunk_size: int = 500_000) -> dict[str, Path]:
    """Verify the Norman inputs and publish the immutable pair assignments and target-coverage figure."""
    output_dir = Path(output_dir)
    pairs, targets, stats = norman_pair_split(Path(data_dir), chunk_size)
    reviewed_inputs = {
        "features": "0dcba3cf4f3095b3fc1fa31b402c562bca7eea8d7d9ffd753e7b446dc37b9e3d",
        "barcodes": "49529cff274aada5757e0b5ce320133437282398a22af14afc314e16eecade66",
        "guides": "daf30337e7f6f07096d57e0d81db784bef00c87bd1fc927f018792c2f7af81e4",
        "matrix": "7af10888c29be7e5be0466af100dfd6c5f1bc87f6d7cbfcb48270248d3639120",
    }
    if {name: info["sha256"] for name, info in stats["source_files"].items()} != reviewed_inputs:
        raise ValueError("The input files differ from the reviewed filtered GSE133344 release.")

    output_dir.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output_dir.parent) as pending:
        stage = Path(pending) / "release"
        (stage / "figures").mkdir(parents=True)
        pairs.to_csv(stage / "pairs.csv", index=False, lineterminator="\n")
        targets.to_csv(stage / "target-coverage.csv", index=False, lineterminator="\n")
        with matplotlib.rc_context(FIGURE_STYLE):
            figure = plot_pair_split_targets(targets)
            for ext in ("png", "svg"):
                metadata = {"Software": "CDSE"} if ext == "png" else {"Creator": "CDSE", "Date": None}
                figure.savefig(stage / f"figures/target-coverage.{ext}", dpi=180, metadata=metadata)
            figure.clear()
        digests = {p.relative_to(stage).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest()
                   for p in sorted(stage.rglob("*")) if p.is_file()}
        manifest = {
            "version": "norman-pairs-v1", "status": "frozen", "dataset": "GSE133344 filtered K562 CRISPRa",
            "panel_version": "k562-review-v1",
            "signed_panel_sha256": "708cc4e0ca9a42891f8551cd4189fc377eb55e3998cd3d59060960ea27c4275c",
            "selection": "Singlet with passing guide coverage, assigned guide identity and positive total expression UMIs.",
            "partition": "Sort unordered eligible gene tuples, permute with NumPy default_rng(4480), first ceil(n/5) to test.",
            "fold_assignment": "Sort development tuples, permute with default_rng(4481), divide using array_split in five folds numbered 1 to 5.",
            "control_hash_convention": "SHA-256 of sorted UTF-8 barcodes with a newline after every barcode, per S/D/T pool.",
            **stats, "python": platform.python_version(),
            "packages": {name: version(name) for name in ("numpy", "pandas", "matplotlib")},
            "output_sha256": digests,
        }
        (stage / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
        # Rename the whole release together so an interrupted run cannot expose a partial split.
        try:
            stage.rename(output_dir)
        except OSError as exc:
            if exc.errno not in {errno.EEXIST, errno.ENOTEMPTY}:
                raise
            existing = output_dir / "manifest.json"
            if not existing.is_file():
                raise ValueError("An existing nonempty directory has no split manifest. Choose a fresh path.") from exc
            previous = json.loads(existing.read_bytes())
            saved = previous["output_sha256"]
            if (previous.get("version") != manifest["version"] or previous.get("status") != "frozen"
                    or set(saved) != set(digests)
                    or any(saved[name] != digests[name] for name in ("pairs.csv", "target-coverage.csv"))):
                raise ValueError("The newly computed cohort differs from the existing freeze. Its files were preserved.") from exc
            for name, digest in saved.items():
                if hashlib.sha256((output_dir / name).read_bytes()).hexdigest() != digest:
                    raise ValueError(f"The stored split artifact no longer matches its manifest: {name}") from exc
    return {name: output_dir / name for name in [*digests, "manifest.json"]}
