"""Download the four original filtered GSE133344 inputs."""

from pathlib import Path
import subprocess
import tempfile

from .norman_release import GEO_BASE_URL, GEO_FILES


def download_norman_files(data_dir: Path) -> dict[str, Path]:
    """Reuse complete GEO files or download to temporary files and verify their sizes."""
    data_dir = Path(data_dir)
    data_dir.mkdir(parents=True, exist_ok=True)
    paths = {}
    for key, (filename, expected_bytes) in GEO_FILES.items():
        destination = data_dir / filename
        paths[key] = destination
        if destination.is_file() and destination.stat().st_size == expected_bytes:
            continue

        with tempfile.NamedTemporaryFile(dir=data_dir, suffix=".part", delete=False) as handle:
            temporary = Path(handle.name)
        try:
            subprocess.run(
                [
                    "curl", "--fail", "--show-error", "--silent", "--location",
                    "--retry", "2", "--connect-timeout", "15",
                    "--output", str(temporary), GEO_BASE_URL + filename,
                ],
                check=True,
            )
            if temporary.stat().st_size != expected_bytes:
                raise ValueError(f"Incomplete GEO file: {filename}")
            temporary.replace(destination)
        finally:
            temporary.unlink(missing_ok=True)
    return paths
