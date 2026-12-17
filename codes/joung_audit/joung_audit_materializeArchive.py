import gzip
import os
from pathlib import Path
import shutil


def materialize_archive(archive: Path) -> Path:
    """Expand the compressed HDF5 container as opaque bytes before reading observation metadata."""
    destination = archive.with_suffix("")
    partial = destination.with_name(destination.name + ".partial")
    with gzip.open(archive, "rb") as source, partial.open("wb") as output:
        shutil.copyfileobj(source, output, length=8 * 1024 * 1024)
    os.replace(partial, destination)
    return destination
