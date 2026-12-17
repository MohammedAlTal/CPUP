"""Create a working copy with the paths expected by the scientific release."""
import argparse
import csv
import hashlib
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory
from zipfile import ZipFile


def materialize(root, destination):
    """Copy the release files into a fresh directory and record their content hashes."""
    root = Path(root).resolve()
    destination = Path(destination).resolve()
    index = root / "ships/paths_table/cpup_path_index.tsv"
    if not index.is_file():
        raise ValueError(f"Run in the CPUP checkout or pass --root. Could not find {index}.")
    if destination.exists():
        raise FileExistsError(f"Choose a new directory. The destination already exists: {destination}")
    destination.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".cpup-workspace-", dir=destination.parent) as tempdir:
        stage = Path(tempdir) / "workspace"
        stage.mkdir()
        with index.open(newline="", encoding="utf-8") as stream:
            entries = list(csv.DictReader(stream, delimiter="\t"))
        if not entries or not {"original", "canonical"} <= entries[0].keys():
            raise ValueError(f"Invalid release path index: {index}")
        files = {}
        for entry in entries:
            original, canonical = Path(entry["original"]), Path(entry["canonical"])
            if any(path.is_absolute() or ".." in path.parts or not path.parts for path in (original, canonical)):
                raise ValueError(f"Invalid relative path in release index: {entry}")
            if original in files:
                raise ValueError(f"Duplicate workspace path: {original}")
            files[original] = root / canonical
        # A conventional Python package can also be installed from this working copy.
        files[Path("src/cpup/__init__.py")] = root / "ships/local_tools/cpup_import_path.py"
        files[Path("src/cpup_run_study.py")] = root / "ships/local_tools/cpup_run_study.py"
        for name in ("README.md", "LICENSE", "pyproject.toml"):
            files[Path(name)] = root / name
        if Path("CONTENTS.csv") in files:
            raise ValueError("The release index reserves CONTENTS.csv for workspace checksums.")
        # These protocols were registered by SHA-256 before documentation links were edited.
        archive = root / "ships/paths_table/paths_table_protocolSnapshots.zip"
        with ZipFile(archive) as snapshots:
            protocols = {Path(name): snapshots.read(name) for name in snapshots.namelist()}
        if any(path not in files or path.parts[0] != "mkd" or path.suffix != ".md" for path in protocols):
            raise ValueError("The protocol snapshots must correspond to Markdown files in the release index.")
        with (stage / "CONTENTS.csv").open("w", newline="", encoding="utf-8") as output:
            writer = csv.writer(output)
            writer.writerow(["path", "sha256"])
            for original, source in sorted(files.items()):
                target = stage / original
                target.parent.mkdir(parents=True, exist_ok=True)
                if original in protocols:
                    target.write_bytes(protocols[original])
                elif original == Path("pyproject.toml"):
                    # The working copy already has a standard src layout.
                    pyproject = source.read_text(encoding="utf-8")
                    pyproject = pyproject.replace('build-backend = "cpup_build_wheel"', 'build-backend = "setuptools.build_meta"')
                    pyproject = pyproject.replace('backend-path = ["ships/local_tools"]\n', '')
                    target.write_text(pyproject, encoding="utf-8")
                else:
                    shutil.copyfile(source, target)
                with target.open("rb") as saved:
                    writer.writerow([original.as_posix(), hashlib.file_digest(saved, "sha256").hexdigest()])
        stage.rename(destination)
    return destination


def main():
    """Parse a checkout and a new directory for a scientific run."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination", type=Path, help="New directory for analysis, notebooks and tests")
    parser.add_argument("--root", type=Path, default=Path.cwd(), help="CPUP checkout containing the path index")
    args = parser.parse_args()
    try:
        print(materialize(args.root, args.destination))
    except (OSError, ValueError) as error:
        parser.exit(1, f"{error}\n")


if __name__ == "__main__":
    main()
