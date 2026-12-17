from hashlib import file_digest
from pathlib import Path
from subprocess import run
from tempfile import NamedTemporaryFile


CHECKPOINT_REVISION = "a24c237737a40f3720f75abb555489e9fe753be6"
SOURCE_REVISION = "cebd6fae655b9c585a4807daa3ac31bb764f06b4"
CHECKPOINT_SHA256 = {
    "args.json": "c18e075e018140cb8b2d9029387b9de26607a5ce6a8ccabd6ead70cd76b95d60",
    "vocab.json": "acca93d114ca62c3f0f50debbd23e8c87f0714f4737764454f6b2b13f2e8580f",
    "best_model.pt": "6cb5d451ab5c4b33eb673adbe4fddc61d2389df1b89b7651a9fe2e557572b922",
}


def scgpt_checkpoint_files(checkpoint_dir):
    """Fetch missing pinned files and check their hashes before loading weights."""
    directory = Path(checkpoint_dir)
    directory.mkdir(parents=True, exist_ok=True)
    for name, expected in CHECKPOINT_SHA256.items():
        path = directory / name
        if path.is_file():
            with path.open("rb") as stream:
                if file_digest(stream, "sha256").hexdigest() == expected:
                    continue
        url = f"https://huggingface.co/wanglab/scGPT-human/resolve/{CHECKPOINT_REVISION}/{name}"
        with NamedTemporaryFile(dir=directory, delete=False) as stream:
            temporary = Path(stream.name)
        try:
            run([
                "curl", "--fail", "--silent", "--show-error", "--location",
                "--retry", "2", "--connect-timeout", "15", "--output", str(temporary), url,
            ], check=True)
            with temporary.open("rb") as stream:
                if file_digest(stream, "sha256").hexdigest() != expected:
                    raise ValueError(f"Invalid SHA-256 for downloaded {name}")
            temporary.replace(path)
        finally:
            temporary.unlink(missing_ok=True)
    return directory
