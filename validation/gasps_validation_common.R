suppressPackageStartupMessages({
  library(Matrix)
  library(ggplot2)
  library(dplyr)
})

`%||%` <- function(x, y) if (is.null(x) || length(x) == 0L) y else x

required_input <- function(variable) {
  path <- Sys.getenv(variable)
  if (!file.exists(path) || dir.exists(path)) {
    stop("Set ", variable, " to the path of the required input file.", call. = FALSE)
  }
  path
}

paper_theme <- function(base_size = 9) {
  theme_classic(base_size = base_size) +
    theme(
      plot.title = element_text(face = "bold", size = base_size + 1),
      plot.subtitle = element_text(size = base_size - 1, colour = "grey30"),
      axis.title = element_text(face = "bold"),
      strip.background = element_rect(fill = "grey95", colour = "grey60", linewidth = 0.3),
      strip.text = element_text(face = "bold"),
      legend.title = element_text(face = "bold"),
      panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.25)
    )
}

save_paper_figure <- function(plot, stem, width, height, dpi = 600) {
  dir.create(dirname(stem), recursive = TRUE, showWarnings = FALSE)
  ggsave(paste0(stem, ".pdf"), plot, width = width, height = height, units = "in", device = cairo_pdf)
  ggsave(paste0(stem, ".png"), plot, width = width, height = height, units = "in", dpi = 300, bg = "white")
  ggsave(
    paste0(stem, ".tiff"), plot, width = width, height = height, units = "in",
    dpi = dpi, compression = "lzw", bg = "white"
  )
}

get_counts <- function(object, assay = NULL) {
  assay <- assay %||% Seurat::DefaultAssay(object)
  tryCatch(
    SeuratObject::LayerData(object, assay = assay, layer = "counts"),
    error = function(e) Seurat::GetAssayData(object, assay = assay, slot = "counts")
  )
}

map_counts_to_symbols <- function(counts) {
  original_features <- as.character(rownames(counts))
  features <- sub("\\.[0-9]+$", "", original_features)
  ensembl_keys <- AnnotationDbi::keys(org.Hs.eg.db::org.Hs.eg.db, keytype = "ENSEMBL")
  is_ensembl <- features %in% ensembl_keys
  symbols <- original_features
  if (any(is_ensembl)) {
    mapped <- AnnotationDbi::mapIds(
      org.Hs.eg.db::org.Hs.eg.db,
      keys = unique(features[is_ensembl]),
      column = "SYMBOL",
      keytype = "ENSEMBL",
      multiVals = "first"
    )
    symbols[is_ensembl] <- unname(mapped[match(features[is_ensembl], names(mapped))])
  }
  totals <- Matrix::rowSums(counts)
  order_index <- order(totals, decreasing = TRUE)
  keep <- order_index[!is.na(symbols[order_index]) & symbols[order_index] != ""]
  keep <- keep[!duplicated(symbols[keep])]
  result <- counts[keep, , drop = FALSE]
  rownames(result) <- unname(symbols[keep])
  result
}

sample_training_cells <- function(meta, sample_col, cell_type_col, samples, max_per_type = 5000L, seed = 1L) {
  set.seed(seed)
  candidate <- rownames(meta)[meta[[sample_col]] %in% samples & !is.na(meta[[cell_type_col]])]
  by_type <- split(candidate, meta[candidate, cell_type_col, drop = TRUE])
  unique(unlist(lapply(by_type, function(cells) sample(cells, min(length(cells), max_per_type))), use.names = FALSE))
}

sample_cells_within_strata <- function(meta, strata, max_per_stratum = 30L, seed = 1L) {
  set.seed(seed)
  keys <- interaction(meta[, strata, drop = FALSE], drop = TRUE, lex.order = TRUE)
  groups <- split(rownames(meta), keys)
  unique(unlist(lapply(groups, function(cells) sample(cells, min(length(cells), max_per_stratum))), use.names = FALSE))
}

tfidf_gene_weight <- function(expr, meta, cancer_label = "Epithelial cell malignant",
                              cell_type_col = "cell_type_predicted", min_pct = 0.05) {
  stopifnot(ncol(expr) == nrow(meta), identical(colnames(expr), rownames(meta)))
  cancer <- meta[[cell_type_col]] == cancer_label
  if (!any(cancer)) stop("No malignant cells in TF-IDF training data")
  tf <- Matrix::rowMeans(expr[, cancer, drop = FALSE])
  cell_types <- sort(unique(meta[[cell_type_col]][!is.na(meta[[cell_type_col]])]))
  expressed_count <- numeric(nrow(expr))
  for (cell_type in cell_types) {
    selected <- which(meta[[cell_type_col]] == cell_type)
    expressed_count <- expressed_count +
      as.numeric(Matrix::rowMeans(expr[, selected, drop = FALSE] > 0) > min_pct)
  }
  idf <- log((length(cell_types) + 1) / (1 + expressed_count))
  weight <- tf * idf
  maximum <- max(weight, na.rm = TRUE)
  if (!is.finite(maximum) || maximum <= 0) stop("TF-IDF weights are all zero or non-finite")
  weight / maximum
}

read_gasps_regulators <- function(path, events) {
  regulators <- data.table::fread(path, data.table = FALSE, check.names = FALSE)
  genes <- regulators[[1L]]
  regulators[[1L]] <- NULL
  rownames(regulators) <- genes
  pattern <- paste0("^mul\\.adj__(", paste(events, collapse = "|"), ")\\.(up|dn)$")
  selected <- grep(pattern, colnames(regulators), value = TRUE)
  expected <- as.vector(outer(paste0("mul.adj__", events), c(".up", ".dn"), paste0))
  missing <- setdiff(expected, selected)
  if (length(missing)) stop("Missing GASPS regulator columns: ", paste(missing, collapse = ", "))
  as.matrix(regulators[, expected, drop = FALSE])
}

prepare_weighted_regulators <- function(regulators, weights) {
  common <- intersect(rownames(regulators), names(weights))
  result <- regulators[common, , drop = FALSE] * weights[common]
  result <- result[rowSums(result != 0) > 0, , drop = FALSE]
  storage.mode(result) <- "double"
  result
}

robust_z_matrix <- function(matrix_value) {
  result <- apply(matrix_value, 2, function(values) {
    center <- median(values, na.rm = TRUE)
    scale <- mad(values, center = center, constant = 1.4826, na.rm = TRUE)
    if (!is.finite(scale) || scale == 0) scale <- sd(values, na.rm = TRUE)
    if (!is.finite(scale) || scale == 0) scale <- 1
    (values - center) / scale
  })
  if (is.null(dim(result))) result <- matrix(result, ncol = 1L)
  rownames(result) <- rownames(matrix_value)
  colnames(result) <- colnames(matrix_value)
  result
}

run_gasps_scores <- function(counts, regulators, base_sc_path, permutations = 100L,
                             workers = 8L, seed = 1L) {
  source(base_sc_path, local = globalenv())
  common <- intersect(rownames(counts), rownames(regulators))
  if (length(common) < 100L) stop("Too few genes overlap counts and GASPS regulators: ", length(common))
  set.seed(seed)
  result <- base5_sc_cpp(
    data = counts[common, , drop = FALSE],
    reg = regulators[common, , drop = FALSE],
    perm = permutations,
    workers = workers
  )
  up <- grep("\\.up_NES$", colnames(result$nes), value = TRUE)
  down <- sub("\\.up_NES$", ".dn_NES", up)
  if (!all(down %in% colnames(result$nes))) stop("GASPS up/down signature pairing failed")
  signed <- result$nes[, up, drop = FALSE] - result$nes[, down, drop = FALSE]
  colnames(signed) <- sub("^mul\\.adj__", "", sub("\\.up_NES$", "", up))
  z <- robust_z_matrix(signed)
  burden <- sqrt(rowMeans(pmax(z, 0)^2))
  list(raw = signed, z = z, burden = burden, base = result)
}

rank_auc <- function(label, score, positive) {
  keep <- !is.na(label) & !is.na(score)
  y <- label[keep] == positive
  x <- score[keep]
  n1 <- sum(y)
  n0 <- sum(!y)
  if (n1 == 0L || n0 == 0L) return(NA_real_)
  (sum(rank(x, ties.method = "average")[y]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

bootstrap_auc_by_cluster <- function(data, cluster, label, score, positive,
                                     iterations = 1000L, seed = 1L) {
  clusters <- unique(data[[cluster]])
  observed <- rank_auc(data[[label]], data[[score]], positive)
  set.seed(seed)
  boot <- replicate(iterations, {
    chosen <- sample(clusters, length(clusters), replace = TRUE)
    sampled <- bind_rows(lapply(seq_along(chosen), function(index) {
      block <- data[data[[cluster]] == chosen[index], , drop = FALSE]
      block$.bootstrap_cluster <- index
      block
    }))
    rank_auc(sampled[[label]], sampled[[score]], positive)
  })
  c(auc = observed, low = unname(quantile(boot, 0.025, na.rm = TRUE)),
    high = unname(quantile(boot, 0.975, na.rm = TRUE)))
}

stage_number <- function(stage) {
  clean <- toupper(trimws(as.character(stage)))
  dplyr::case_when(
    grepl("^T4", clean) ~ 4,
    grepl("^T3", clean) ~ 3,
    grepl("^T2", clean) ~ 2,
    grepl("^T1", clean) ~ 1,
    grepl("^IV", clean) ~ 4,
    grepl("^III", clean) ~ 3,
    grepl("^II", clean) ~ 2,
    grepl("^I", clean) ~ 1,
    TRUE ~ NA_real_
  )
}

write_tsv <- function(data, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  data.table::fwrite(data, path, sep = "\t", quote = FALSE, na = "NA")
}
