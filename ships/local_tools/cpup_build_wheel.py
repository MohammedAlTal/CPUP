"""Expose the canonical CPUP sources to setuptools using their scientific import names."""
from contextlib import contextmanager
import csv
import hashlib
import os
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory

from setuptools import build_meta


@contextmanager
def package_layout(*, editable=False):
    """Prepare a standard Python source layout for a wheel, editable install or source distribution."""
    root = Path(__file__).resolve().parents[2]
    index = root / "ships/paths_table/cpup_path_index.tsv"
    with index.open(newline="", encoding="utf-8") as stream:
        modules = {}
        for row in csv.DictReader(stream, delimiter="\t"):
            original = row["original"]
            is_source = original.startswith("src/cdse_panel/") and original.endswith(".py")
            if is_source or original.startswith("licenses/"):
                modules[Path(original)] = root / row["canonical"]
    if Path("src/cdse_panel/__init__.py") not in modules:
        raise ValueError("The CPUP path index is missing the scientific Python package.")
    modules[Path("src/cpup/__init__.py")] = root / "ships/local_tools/cpup_import_path.py"
    modules[Path("src/cpup_run_study.py")] = root / "ships/local_tools/cpup_run_study.py"
    pyproject = (root / "pyproject.toml").read_text(encoding="utf-8")
    pyproject = pyproject.replace('build-backend = "cpup_build_wheel"', 'build-backend = "setuptools.build_meta"')
    pyproject = pyproject.replace('backend-path = ["ships/local_tools"]\n', '')
    cwd = Path.cwd()
    parent = root / "build/cpup-editable" if editable else None
    if editable:
        parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=parent) as scratch:
        stage = Path(scratch) / "project"
        stage.mkdir()
        for target, source in modules.items():
            module = stage / target
            module.parent.mkdir(parents=True, exist_ok=True)
            if editable:
                module.symlink_to(source)
            else:
                shutil.copyfile(source, module)
        for name in ("README.md", "LICENSE"):
            shutil.copyfile(root / name, stage / name)
        (stage / "pyproject.toml").write_text(pyproject, encoding="utf-8")
        if editable:
            # Editable wheels refer to this directory after the build subprocess exits.
            key = hashlib.sha256(index.read_bytes() + pyproject.encode()).hexdigest()[:16]
            retained = parent / key
            if not retained.exists():
                try:
                    stage.rename(retained)
                except OSError:
                    if not retained.is_dir():
                        raise
            stage = retained
        try:
            os.chdir(stage)
            yield
        finally:
            os.chdir(cwd)


def build_wheel(wheel_directory, config_settings=None, metadata_directory=None):
    output = str(Path(wheel_directory).resolve())
    with package_layout():
        return build_meta.build_wheel(output, config_settings, metadata_directory)


def build_sdist(sdist_directory, config_settings=None):
    output = str(Path(sdist_directory).resolve())
    with package_layout():
        return build_meta.build_sdist(output, config_settings)


def build_editable(wheel_directory, config_settings=None, metadata_directory=None):
    output = str(Path(wheel_directory).resolve())
    with package_layout(editable=True):
        return build_meta.build_editable(output, config_settings, metadata_directory)
