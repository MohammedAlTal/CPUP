import hashlib
import json
import platform
import sys
from importlib.metadata import version
from pathlib import Path

from threadpoolctl import threadpool_info


def replay_environment():
    """Describe and fingerprint the scientific runtime without machine-specific file paths."""
    packages = ["numpy", "pandas", "scipy", "scikit-learn", "matplotlib", "Pillow", "threadpoolctl"]
    libraries = [{key: library.get(key) for key in ["internal_api", "version", "threading_layer", "architecture"]}
                 for library in threadpool_info()]
    environment = {"system": platform.system(), "system_release": platform.release(),
                   "architecture": platform.machine(), "python": platform.python_version(),
                   "python_executable_sha256": hashlib.sha256(Path(sys.executable).read_bytes()).hexdigest(),
                   "packages": {p: version(p) for p in packages}, "numeric_libraries": libraries}
    fingerprint = hashlib.sha256(json.dumps(environment, sort_keys=True).encode()).hexdigest()
    return {**environment, "sha256": fingerprint}
