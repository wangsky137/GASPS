#!/usr/bin/env Rscript

tfidf_gene_weight <- function(expr, meta, cancer_label = "Epithelial cell malignant",
                              cell_type_col = "cell_type_predicted", min_pct = 0.05) {
  stopifnot(ncol(expr) == nrow(meta), identical(colnames(expr), rownames(meta)))
  if (!cell_type_col %in% names(meta)) stop("Missing cell type column: ", cell_type_col)
  cell_labels <- meta[[cell_type_col]]
  cancer <- which(cell_labels == cancer_label)
  if (!length(cancer)) stop("No cells with the target label: ", cancer_label)
  tf <- Matrix::rowMeans(expr[, cancer, drop = FALSE])
  cell_types <- sort(unique(cell_labels))
  expressed_count <- numeric(nrow(expr))
  for (cell_type in cell_types) {
    selected <- which(cell_labels == cell_type)
    expressed_count <- expressed_count +
      as.numeric(Matrix::rowMeans(expr[, selected, drop = FALSE] > 0) > min_pct)
  }
  idf <- log((length(cell_types) + 1) / (1 + expressed_count))
  weight <- tf * idf
  maximum <- max(weight, na.rm = TRUE)
  if (!is.finite(maximum) || maximum <= 0) stop("TF-IDF weights are all zero or non-finite")
  weight / maximum
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  usage <- paste(
    "Usage: Rscript validation/calculate_tfidf_weights.R",
    "COUNTS.rds ANNOTATIONS.tsv WEIGHTS.rds [TARGET_LABEL] [CELL_TYPE_COLUMN]"
  )
  if (identical(args, "--help")) {
    cat(usage, "\n")
    quit(status = 0L)
  }
  if (length(args) < 3L || length(args) > 5L) stop(usage, call. = FALSE)

  target_label <- if (length(args) >= 4L) args[[4L]] else "Epithelial cell malignant"
  cell_type_column <- if (length(args) >= 5L) args[[5L]] else "cell_type_predicted"

  loadNamespace("Matrix")
  counts <- readRDS(args[[1L]])
  if (is.null(rownames(counts)) || anyDuplicated(rownames(counts)) ||
      is.null(colnames(counts)) || anyDuplicated(colnames(counts))) {
    stop("Counts must have unique gene names and cell IDs.", call. = FALSE)
  }
  annotations <- read.delim(args[[2L]], row.names = "cell", colClasses = "character",
                            check.names = FALSE)
  if (!all(colnames(counts) %in% rownames(annotations))) {
    stop("Annotations must include every cell ID in the counts matrix.", call. = FALSE)
  }
  annotations <- annotations[colnames(counts), , drop = FALSE]
  weights <- tfidf_gene_weight(counts, annotations, target_label, cell_type_column)

  dir.create(dirname(args[[3L]]), recursive = TRUE, showWarnings = FALSE)
  saveRDS(weights, args[[3L]])
}
