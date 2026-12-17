from pathlib import Path

import h5py
import pandas as pd

from .design_column import design_column


def metadata_only(source: Path) -> tuple[pd.DataFrame, dict[str, list[str]], dict[str, list[str]]]:
    """Read only the published TF assignments, available design strata, and the gene identifier axis."""
    with h5py.File(source, "r") as container:
        obs = container["obs"]
        obs_names = sorted(obs.keys())
        allowed = ("TF", "batch", "sample", "library", "replicate", "media", "medium", "time")
        columns = [key for key in allowed if key in obs]
        if "TF" not in columns:
            raise ValueError("Expected the publisher's TF design column")
        annotations = pd.DataFrame({key: design_column(obs, key) for key in columns})
        var = container["var"]
        index_label = var.attrs.get("_index", "_index")
        if isinstance(index_label, bytes):
            index_label = index_label.decode()
        feature_key = str(index_label)
        if feature_key not in var and "index" in var:
            feature_key = "index"
        axes = {"processed": var[feature_key].asstr()[:].tolist()}
        paths_read = [f"/obs/{key}" for key in columns] + [f"/var/{feature_key}"]
        for path in ("/raw/var/_index", "/raw/var/index"):
            if path in container:
                axes["raw"] = container[path].asstr()[:].tolist()
                paths_read.append(path)
                break
        audit = {
            "obs_field_names": obs_names,
            "var_field_names": sorted(var.keys()),
            "read_annotation_fields": paths_read,
        }
    return annotations, axes, audit
