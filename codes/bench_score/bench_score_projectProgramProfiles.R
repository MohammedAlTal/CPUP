# Project the original archive vectors onto the frozen marker lists by frozen Norman symbol or documented same-ID HGNC previous symbol.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 4L)
pred <- readRDS(args[1])
meta <- readRDS(args[2])
markers <- read.delim(args[3], stringsAsFactors = FALSE)
stage <- args[4]
stopifnot(length(pred) == 50L, length(meta) == 50L)
archive_names <- vapply(pred, function(item) item$name, "")
archive_ids <- vapply(meta, function(item) item$id, "")
methods <- c("ground_truth", "additive_model", "gears", "scgpt", "scfoundation",
             "scbert", "geneformer", "uce", "cpa")
programs <- sort(unique(markers$program_id))
stopifnot(length(programs) == 32L)
for (seed in 1:5) {
    prefix <- paste0("norman_from_scfoundation-", seed, "-")
    observed <- pred[[match(paste0(prefix, "ground_truth"), archive_names)]]
    split <- meta[[match(observed$id, archive_ids)]]$test_train_labels
    conditions <- unlist(split, use.names = FALSE)
    roles <- rep(names(split), lengths(split))
    stopifnot(length(conditions) == 225L, !anyDuplicated(conditions),
              setequal(conditions, names(observed$prediction)))
    genes <- names(observed$prediction[["ctrl"]])
    stopifnot(length(genes) == 19264L, !anyDuplicated(genes))
    if (seed == 1L) {
        first_genes <- genes
        idx <- match(markers$norman_symbol, genes)
        missing <- is.na(idx)
        idx[missing] <- match(markers$approved_symbol[missing], genes)
        markers$measured <- !is.na(idx)
        markers$archive_symbol <- genes[idx]
        markers$match_type <- ifelse(!is.na(idx), ifelse(missing, "HGNC previous symbol", "exact"), "absent")
        mapped <- unique(markers[markers$measured, c("stable_gene_id", "archive_symbol")])
        stopifnot(!anyDuplicated(mapped$stable_gene_id), !anyDuplicated(mapped$archive_symbol))
        available <- markers$measured
        parents <- grep("\\+ctrl$", names(observed$prediction), value = TRUE)
        stopifnot(length(parents) == 100L)
        training_reference <- vapply(observed$prediction[c("ctrl", parents)], function(x) x[idx[available]], numeric(sum(available)))
        all_profiles <- vapply(observed$prediction, function(x) x[idx[available]], numeric(sum(available)))
        markers$training_signal <- FALSE
        markers$nonzero_truth <- FALSE
        markers$variable_anywhere <- FALSE
        markers$training_signal[available] <- apply(training_reference, 1L, function(x) max(x) > min(x))
        markers$nonzero_truth[available] <- apply(all_profiles, 1L, function(x) any(x != 0))
        markers$variable_anywhere[available] <- apply(all_profiles, 1L, function(x) max(x) > min(x))
        write.table(markers, file.path(stage, "markers.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
        use <- lapply(programs, function(program) idx[markers$program_id == program & !is.na(idx)])
        stopifnot(all(lengths(use) >= 4L))
        writeLines(programs, file.path(stage, "programs.txt"))
    }
    stopifnot(identical(genes, first_genes))
    write.table(data.frame(perturbation = conditions, role = roles),
                file.path(stage, paste0(seed, ".tsv")), sep = "\t", row.names = FALSE, quote = FALSE)
    for (method in methods) {
        item <- pred[[match(paste0(prefix, method), archive_names)]]
        info <- meta[[match(item$id, archive_ids)]]
        stopifnot(identical(lapply(split, sort), lapply(info$test_train_labels, sort)))
        row_ids <- if (method == "ground_truth") conditions else conditions[roles != "train"]
        standardized_names <- sub("_", "+", names(item$prediction), fixed = TRUE)
        rows <- match(row_ids, standardized_names)
        stopifnot(!anyNA(rows), !anyDuplicated(standardized_names))
        projected <- vapply(item$prediction[rows], function(values) {
            stopifnot(identical(names(values), genes))
            vapply(use, function(i) mean(values[i]), 0.0)
        }, numeric(length(programs)))
        stopifnot(all(is.finite(projected)))
        writeBin(as.vector(projected), file.path(stage, paste0(seed, "-", method, ".bin")), endian = "little")
    }
}
