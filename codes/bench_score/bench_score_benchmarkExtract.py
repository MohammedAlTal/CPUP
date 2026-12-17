import subprocess
from pathlib import Path

import numpy as np
import pandas as pd


# Base R reads the authors' serialized vectors without converting their original numeric values to text.
EXTRACT = r"""
args <- commandArgs(trailingOnly=TRUE)
pred <- readRDS(args[1])
meta <- readRDS(args[2])
stopifnot(length(pred)==50L, length(meta)==50L)
setwd(args[3])
for (seed in 1:5) {
    run <- paste0("norman_from_scfoundation-", seed, "-")
    keys <- vapply(pred, function(x) x$name, "")
    truth <- pred[[match(paste0(run, "ground_truth"), keys)]]
    reference <- meta[[match(truth$id, vapply(meta, function(x) x$id, ""))]]
    split <- reference$test_train_labels
    cond <- unlist(split, use.names=FALSE)
    role <- rep(names(split), lengths(split))
    stopifnot(length(cond)==225L, !anyDuplicated(cond), setequal(cond, names(truth$prediction)))
    control <- truth$prediction[["ctrl"]]
    top <- order(-control, method="radix")[1:1000]
    genes <- names(control)[top]
    stopifnot(!anyDuplicated(genes))
    if (seed == 1L) {
        writeLines(genes, "genes.txt")
        gene_order <- names(control)
    }
    stopifnot(identical(names(control), gene_order), identical(genes, gene_order[top]))
    write.table(data.frame(seed, perturbation=cond, train=role), paste0(seed,".tsv"),
                quote=FALSE, row.names=FALSE, sep="\t")
    for (method in c("ground_truth", "additive_model", "gears", "scgpt", "scfoundation",
                     "scbert", "geneformer", "uce", "cpa")) {
        item <- pred[[match(paste0(run, method), keys)]]
        config <- meta[[match(item$id, vapply(meta, function(x) x$id, ""))]]
        stopifnot(identical(lapply(config$test_train_labels, sort), lapply(split, sort)))
        take <- if (method=="ground_truth") cond else cond[role!="train"]
        ix <- match(take, sub("_", "+", names(item$prediction), fixed=TRUE))
        stopifnot(!anyNA(ix))
        out <- vapply(item$prediction[ix], function(x) {
            stopifnot(identical(names(x), gene_order))
            unname(x[top])
        }, numeric(1000L))
        stopifnot(all(is.finite(out)))
        writeBin(as.vector(out), paste0(seed, "-", method, ".bin"), endian="little")
    }
}
"""


def benchmark_extract(cache: Path, stage: Path):
    """Extract condition profiles and archived forecasts on the 1,000 control-ranked genes."""
    files = [cache / f"double_perturbation_results_{key}.RDS" for key in ("predictions", "parameters")]
    subprocess.run(["Rscript", "--vanilla", "-", *files, stage.resolve()], input=EXTRACT, text=True, check=True)
    genes = (stage / "genes.txt").read_text().splitlines()
    splits = pd.concat([pd.read_csv(stage / f"{s}.tsv", sep="\t") for s in range(1, 6)], ignore_index=True)
    values = {p.stem: np.fromfile(p, dtype="<f8").reshape(-1, 1000) for p in stage.glob("*.bin")}
    return genes, splits, values
