import argparse
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd
import sklearn
from threadpoolctl import threadpool_limits

from .retrieval_norman import retrieval_norman
from .retrieval_splits import retrieval_splits
from .retrieval_tables import retrieval_tables
from .v1_release_files import v1_release_files


def retrieval_cli():
    """Fit the two screens, reproduce reference curves and export scores and paired diagnostics."""
    arg = argparse.ArgumentParser(description="Compare partner-conditioned ranking against published and local controls.")
    arg.add_argument("--root",type=Path,default=Path.cwd())
    arg.add_argument("--output",type=Path)
    arg.add_argument("--from-archive",action="store_true",help="Verify the original archived predictions and THP-1 H5AD.")
    arg.add_argument("--cache",type=Path,default=Path.home()/"Library/Caches/cdse/benchmark")
    args = arg.parse_args()
    root = args.root.resolve()
    base = root/"results/published_benchmark"
    output = args.output or root/"results/interaction_retrieval"
    refs = root/"data/program-panels/norman-retrieval"
    source = root/"data/program-panels/thp1-review-v1/retrieval.npz"
    if args.from_archive:
        from .retrieval_archive import retrieval_archive
        from .retrieval_wessels import retrieval_wessels
        retrieval_archive(root,args.cache,refs)
        retrieval_wessels(root,source)
    receipt = json.loads((refs/"reference-audit.json").read_text())
    if (receipt["verified_points"]!=808 or receipt["max_error"]>1e-12
            or hashlib.sha256((refs/"reference-metrics.csv").read_bytes()).hexdigest()!=receipt["metrics_sha256"]):
        raise ValueError("Unexpected archived reference metrics.")
    inputs = [base/k for k in ("profiles.npz","splits.csv","interaction-curves.csv","archive-audit.json")]
    inputs.extend([refs/"reference-audit.json",refs/"reference-metrics.csv",source,root/"mkd/ensemble/interaction-retrieval.md"])
    checks = {str(f.relative_to(root)):hashlib.sha256(f.read_bytes()).hexdigest() for f in inputs}
    with np.load(source,allow_pickle=False) as blob:
        wessels = dict(blob)
    if (wessels["singles"].shape!=(26,1000) or wessels["doubles"].shape!=(136,1000)
            or (wessels["support"].min(axis=1)>=30).sum()!=86):
        raise ValueError("Unexpected THP-1 screen dimensions.")
    output.mkdir(parents=True,exist_ok=True)
    with threadpool_limits(limits=1), TemporaryDirectory(dir=output) as tmp:
        blocks = []
        for name, data in [("Norman",retrieval_norman(base)), ("Wessels",wessels)]:
            for block in retrieval_splits(data,name,sensitivity=True):
                print(name,block["endpoint"],block["split"],flush=True)
                blocks.append(block)
        stage = Path(tmp)
        tables = retrieval_tables(blocks,pd.read_csv(refs/"reference-metrics.csv"),pd.read_csv(base/"interaction-curves.csv"))
        for name,frame in tables.items():
            frame.to_csv(stage/(name+".csv"),index=False,float_format="%.14g")
        predictions = {}
        for b in blocks:
            key = b["screen"]+str(b["split"])
            predictions[key+"_pairs"] = b["pairs"]
            predictions[b["screen"]+"_genes"] = b["genes"]
            predictions[key+"_score"] = b["scores"]["partner"]
            predictions[key+"_direction"] = b["signs"]["partner"].astype("i1")
            predictions[b["endpoint"]+str(b["split"])+"_labels"] = b["labels"]
        np.savez_compressed(stage/"partner-predictions.npz",**predictions)
        manifest = dict(input_sha256=checks,output_sha256=v1_release_files(stage),versions={
                        "sklearn":sklearn.__version__,"numpy":np.__version__,"pandas":pd.__version__},
                        method="Training-only 96th percentile, two directions, 5 inner folds, 100 boosting iterations.",
                        primary="Mean average precision across the five published splits vs gene-wise ridge.",
                        resampling="2000 resamples of unique pairs, seed 4552, fixed held-out scores, repeated splits kept together.",
                        followup="Matched-support ablation and THP-1 MED-family omission are exploratory.",
                        wessels="First array compared with A singles, second with B singles and T controls. Same-sign joint threshold.")
        (stage/"manifest.json").write_text(json.dumps(manifest,indent=2)+"\n")
        for f in stage.iterdir():
            f.replace(output/f.name)
    print(output)


if __name__ == "__main__":
    retrieval_cli()
