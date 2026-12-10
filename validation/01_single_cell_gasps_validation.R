#!/usr/bin/env Rscript

script_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
script_dir <- dirname(normalizePath(sub("^--file=", "", script_arg), mustWork = TRUE))
root <- Sys.getenv("GASPS_ROOT", getwd())
project_library <- file.path(root, "R_libs")
shared_library <- Sys.getenv(
  "GASPS_SHARED_R_LIB",
  ""
)
cluster_library <- Sys.getenv(
  "GASPS_CLUSTER_R_LIB",
  ""
)
available_libraries <- c(project_library, shared_library, cluster_library)
.libPaths(unique(c(available_libraries[dir.exists(available_libraries)], .libPaths())))

suppressPackageStartupMessages({
  library(Seurat)
  library(schard)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
  library(data.table)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(patchwork)
  library(cluster)
})
source(file.path(script_dir, "gasps_validation_common.R"))
source(file.path(script_dir, "calculate_tfidf_weights.R"))

options(stringsAsFactors = FALSE, future.globals.maxSize = 200 * 1024^3)
set.seed(20260810)

h5ad_path <- Sys.getenv(
  "GASPS_SC_H5AD",
  ""
)
regulator_path <- required_input("GASPS_REGULATORS")
base_sc_path <- required_input("GASPS_BASE_SC")
permutations <- as.integer(Sys.getenv("GASPS_PERM", "100"))
workers <- as.integer(Sys.getenv("GASPS_WORKERS", "12"))
max_training_per_type <- as.integer(Sys.getenv("GASPS_TRAIN_PER_TYPE", "2500"))
max_validation_per_stratum <- as.integer(Sys.getenv("GASPS_VALID_PER_STRATUM", "20"))
max_mutation_cells_per_group <- as.integer(Sys.getenv("GASPS_MUTATION_CELLS_PER_GROUP", "1000"))
max_clone_cells <- as.integer(Sys.getenv("GASPS_CLONE_CELLS", "400"))
max_clone_reference_cells <- as.integer(Sys.getenv("GASPS_CLONE_REFERENCE_CELLS", "300"))

out_dir <- file.path(root, "gasps_validation")
figure_dir <- file.path(out_dir, "figures")
table_dir <- file.path(out_dir, "source_data")
cache_dir <- file.path(out_dir, "cache")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)

events <- c(
  "EGFR__MUT", "KRAS__MUT", "STK11__MUT", "TP53__MUT",
  "MYC__AMP", "NKX2.1__AMP", "EGFR__AMP", "CDKN2A__DEL"
)
regulators <- read_gasps_regulators(regulator_path, events)
# Version the caches because Figure 1E now draws cells only from LUAD primary
# and metastatic tumors.  Do not reuse the prior broader lung-cancer selection.
bundle_path <- file.path(cache_dir, "single_cell_validation_bundle_luad_tumor_mutation1000.rds")
score_path <- file.path(cache_dir, "single_cell_patient_crossfit_scores_luad_tumor_mutation1000.rds")
spatial_weight_path <- file.path(cache_dir, "single_cell_patient_tfidf_weights_for_spatial.rds")

mode_value <- function(values) {
  values <- values[!is.na(values) & values != "nan"]
  if (!length(values)) return(NA_character_)
  names(sort(table(values), decreasing = TRUE))[1]
}

sample_ids_balanced <- function(data, id_column, group_column, maximum, seed) {
  set.seed(seed)
  groups <- split(data[[id_column]], data[[group_column]], drop = TRUE)
  groups <- lapply(groups, sample)
  offsets <- setNames(rep(1L, length(groups)), names(groups))
  selected <- character()
  while (length(selected) < maximum) {
    active <- names(groups)[vapply(names(groups), function(group) {
      offsets[[group]] <= length(groups[[group]])
    }, logical(1))]
    if (!length(active)) break
    for (group in sample(active)) {
      selected <- c(selected, groups[[group]][offsets[[group]]])
      offsets[[group]] <- offsets[[group]] + 1L
      if (length(selected) == maximum) break
    }
  }
  unique(selected)
}

if (!file.exists(bundle_path)) {
  if (!file.exists(h5ad_path)) {
    stop("Set GASPS_SC_H5AD to the annotated lung cancer atlas or a prepared H5AD subset.")
  }
  message("Loading lung atlas: ", h5ad_path)
  luCa <- schard::h5ad2seurat(h5ad_path)
  meta <- luCa@meta.data
  required_meta <- c(
    "sample", "cell_type_predicted", "tumor_stage", "uicc_stage", "study",
    "origin", "disease", "EGFR_mutation", "TP53_mutation", "KRAS_mutation"
  )
  missing_meta <- setdiff(required_meta, colnames(meta))
  if (length(missing_meta)) stop("Missing atlas metadata: ", paste(missing_meta, collapse = ", "))

  cancer_sample <- meta$disease %in% c(
    "lung adenocarcinoma", "squamous cell lung carcinoma", "non-small cell lung carcinoma"
  ) & meta$origin %in% c("tumor_primary", "tumor_metastasis")
  mutation_luad_tumor <- meta$disease == "lung adenocarcinoma" &
    meta$origin %in% c("tumor_primary", "tumor_metastasis")
  epithelial <- meta$cell_type_predicted %in% c(
    "Epithelial cell malignant", "Alveolar cell type 1"
  )
  validation_meta <- meta[cancer_sample & epithelial, , drop = FALSE]
  validation_meta$truth <- ifelse(
    validation_meta$cell_type_predicted == "Epithelial cell malignant",
    "Malignant", "Non-malignant epithelial"
  )
  validation_cells <- sample_cells_within_strata(
    validation_meta, c("sample", "truth"), max_validation_per_stratum, seed = 1101
  )

  mutation_cells <- unique(unlist(lapply(seq_along(c("EGFR", "KRAS", "TP53")), function(gene_index) {
    gene <- c("EGFR", "KRAS", "TP53")[gene_index]
    status_column <- paste0(gene, "_mutation")
    unique(unlist(lapply(seq_along(c("mutated", "not mutated")), function(status_index) {
      status <- c("mutated", "not mutated")[status_index]
      candidates <- meta %>%
        mutate(cell = rownames(meta)) %>%
        filter(
          mutation_luad_tumor,
          cell_type_predicted == "Epithelial cell malignant",
          .data[[status_column]] == status
        )
      sample_ids_balanced(
        candidates, "cell", "sample", max_mutation_cells_per_group,
        1100 + 10 * gene_index + status_index
      )
    }), use.names = FALSE))
  }), use.names = FALSE))

  sample_cell_counts <- meta %>%
    mutate(cell = rownames(meta)) %>%
    filter(cell_type_predicted == "Epithelial cell malignant") %>%
    count(sample, name = "n_malignant") %>%
    left_join(
      meta %>%
        mutate(cell = rownames(meta)) %>%
        filter(cell_type_predicted == "Fibroblast") %>%
        count(sample, name = "n_reference"),
      by = "sample"
    ) %>%
    mutate(n_reference = tidyr::replace_na(n_reference, 0L)) %>%
    filter(n_malignant >= 100, n_reference >= 50)
  double_mutant_samples <- meta %>%
    filter(
      cell_type_predicted == "Epithelial cell malignant",
      EGFR_mutation == "mutated", TP53_mutation == "mutated"
    ) %>%
    distinct(sample) %>%
    pull(sample)
  clone_candidates <- sample_cell_counts %>%
    mutate(
      clone_selection_basis = ifelse(
        sample %in% double_mutant_samples,
        "EGFR/TP53-annotated, inferCNV-reference eligible",
        "inferCNV-reference eligible fallback"
      ),
      mutation_priority = sample %in% double_mutant_samples
    ) %>%
    arrange(desc(mutation_priority), desc(n_malignant))
  clone_sample <- if (nrow(clone_candidates)) clone_candidates$sample[1] else NA_character_
  clone_selection_basis <- if (nrow(clone_candidates)) clone_candidates$clone_selection_basis[1] else NA_character_
  clone_cells <- character()
  clone_reference_cells <- character()
  if (!is.na(clone_sample)) {
    candidates <- rownames(meta)[
      meta$sample == clone_sample & meta$cell_type_predicted == "Epithelial cell malignant"
    ]
    set.seed(1103)
    clone_cells <- sample(candidates, min(length(candidates), max_clone_cells))
    reference_candidates <- rownames(meta)[
      meta$sample == clone_sample & meta$cell_type_predicted == "Fibroblast"
    ]
    set.seed(1108)
    clone_reference_cells <- sample(
      reference_candidates,
      min(length(reference_candidates), max_clone_reference_cells)
    )
  }

  samples <- sort(unique(meta$sample[!is.na(meta$sample)]))
  set.seed(1104)
  samples <- sample(samples)
  sample_fold <- setNames(rep(1:2, length.out = length(samples)), samples)
  meta$crossfit_fold <- unname(sample_fold[meta$sample])

  train_fold_1 <- sample_training_cells(
    meta, "sample", "cell_type_predicted", samples[sample_fold == 2],
    max_training_per_type, seed = 1105
  )
  train_fold_2 <- sample_training_cells(
    meta, "sample", "cell_type_predicted", samples[sample_fold == 1],
    max_training_per_type, seed = 1106
  )
  all_weight_cells <- sample_training_cells(
    meta, "sample", "cell_type_predicted", samples,
    max_training_per_type * 2L, seed = 1107
  )
  scoring_cells <- unique(c(validation_cells, mutation_cells, clone_cells))
  bundle_cells <- unique(c(
    scoring_cells, clone_reference_cells,
    train_fold_1, train_fold_2, all_weight_cells
  ))

  raw_counts <- get_counts(luCa, assay = "RNA")
  raw_counts <- raw_counts[, bundle_cells, drop = FALSE]
  message("Mapping ", nrow(raw_counts), " features to unique gene symbols")
  symbol_counts <- map_counts_to_symbols(raw_counts)

  reduction_names <- Seurat::Reductions(luCa)
  umap_name <- if ("Xumap_" %in% reduction_names) {
    "Xumap_"
  } else {
    candidates <- grep("umap", reduction_names, ignore.case = TRUE, value = TRUE)
    if (length(candidates)) candidates[1] else NA_character_
  }
  embedding <- if (!is.na(umap_name)) {
    Seurat::Embeddings(luCa, reduction = umap_name)[scoring_cells, 1:2, drop = FALSE]
  } else {
    matrix(NA_real_, nrow = length(scoring_cells), ncol = 2,
           dimnames = list(scoring_cells, c("UMAP_1", "UMAP_2")))
  }

  bundle <- list(
    counts = symbol_counts,
    meta = meta[bundle_cells, , drop = FALSE],
    scoring_cells = scoring_cells,
    validation_cells = validation_cells,
    mutation_cells = mutation_cells,
    clone_cells = clone_cells,
    clone_reference_cells = clone_reference_cells,
    clone_sample = clone_sample,
    clone_selection_basis = clone_selection_basis,
    training = list(`1` = train_fold_1, `2` = train_fold_2, all = all_weight_cells),
    embedding = embedding,
    umap_name = umap_name
  )
  saveRDS(bundle, bundle_path, compress = FALSE)
  rm(luCa, raw_counts, symbol_counts)
  invisible(gc())
} else {
  message("Using cached single-cell bundle: ", bundle_path)
  bundle <- readRDS(bundle_path)
}

# Use the true donor identifier for cross-fitting and inference. The sample field
# can contain multiple specimens from one donor and would otherwise leak a donor
# between training and validation folds.
bundle$meta$patient_id <- if ("donor_id" %in% colnames(bundle$meta)) {
  ifelse(
    is.na(bundle$meta$donor_id) | bundle$meta$donor_id == "",
    as.character(bundle$meta$sample), as.character(bundle$meta$donor_id)
  )
} else {
  as.character(bundle$meta$sample)
}
patients <- sort(unique(bundle$meta$patient_id[!is.na(bundle$meta$patient_id)]))
set.seed(1104)
patients <- sample(patients)
patient_fold <- setNames(rep(1:2, length.out = length(patients)), patients)
bundle$meta$crossfit_fold <- unname(patient_fold[bundle$meta$patient_id])
bundle$training <- list(
  `1` = sample_training_cells(
    bundle$meta, "patient_id", "cell_type_predicted", patients[patient_fold == 2],
    max_training_per_type, seed = 1105
  ),
  `2` = sample_training_cells(
    bundle$meta, "patient_id", "cell_type_predicted", patients[patient_fold == 1],
    max_training_per_type, seed = 1106
  ),
  all = sample_training_cells(
    bundle$meta, "patient_id", "cell_type_predicted", patients,
    max_training_per_type * 2L, seed = 1107
  )
)

if (!file.exists(score_path)) {
  fold_results <- list()
  for (fold in 1:2) {
    message("Cross-fitting fold ", fold, "/2")
    training_cells <- bundle$training[[as.character(fold)]]
    training_counts <- bundle$counts[, training_cells, drop = FALSE]
    training_meta <- bundle$meta[training_cells, , drop = FALSE]
    weights <- tfidf_gene_weight(training_counts, training_meta)
    weighted_regulators <- prepare_weighted_regulators(regulators, weights)
    fold_cells <- bundle$scoring_cells[
      bundle$meta[bundle$scoring_cells, "crossfit_fold", drop = TRUE] == fold
    ]
    fold_results[[fold]] <- run_gasps_scores(
      bundle$counts[, fold_cells, drop = FALSE], weighted_regulators,
      base_sc_path, permutations, workers, seed = 1200 + fold
    )
  }
  score_z <- do.call(rbind, lapply(fold_results, `[[`, "z"))
  score_raw <- do.call(rbind, lapply(fold_results, `[[`, "raw"))
  burden <- sqrt(rowMeans(pmax(score_z, 0)^2))
  score_result <- list(z = score_z, raw = score_raw, burden = burden)
  saveRDS(score_result, score_path, compress = FALSE)

  all_counts <- bundle$counts[, bundle$training$all, drop = FALSE]
  all_meta <- bundle$meta[bundle$training$all, , drop = FALSE]
  spatial_weights <- tfidf_gene_weight(all_counts, all_meta)
  saveRDS(spatial_weights, spatial_weight_path)
} else {
  message("Using cached cross-fitted GASPS scores: ", score_path)
  score_result <- readRDS(score_path)
  if (!file.exists(spatial_weight_path)) {
    all_counts <- bundle$counts[, bundle$training$all, drop = FALSE]
    all_meta <- bundle$meta[bundle$training$all, , drop = FALSE]
    saveRDS(tfidf_gene_weight(all_counts, all_meta), spatial_weight_path)
  }
}

scored_cells <- rownames(score_result$z)
scored <- bundle$meta[scored_cells, , drop = FALSE] %>%
  mutate(
    cell = rownames(.),
    truth = ifelse(cell_type_predicted == "Epithelial cell malignant",
                   "Malignant", "Non-malignant epithelial"),
    GASPS_burden = unname(score_result$burden[cell])
  )
for (event in colnames(score_result$z)) scored[[event]] <- score_result$z[scored$cell, event]

embedding <- as.data.frame(bundle$embedding)
colnames(embedding)[1:2] <- c("UMAP_1", "UMAP_2")
embedding$cell <- rownames(embedding)
scored <- left_join(scored, embedding, by = "cell")

validation <- scored %>% filter(cell %in% bundle$validation_cells)
patient_class <- validation %>%
  group_by(patient_id, truth) %>%
  summarise(
    GASPS_burden = median(GASPS_burden),
    n_cells = n(), n_samples = n_distinct(sample), .groups = "drop"
  )
paired <- patient_class %>%
  select(patient_id, truth, GASPS_burden) %>%
  pivot_wider(names_from = truth, values_from = GASPS_burden) %>%
  filter(!is.na(Malignant), !is.na(`Non-malignant epithelial`)) %>%
  mutate(
    patient_delta = Malignant - `Non-malignant epithelial`,
    patient_rank = rank(patient_delta, ties.method = "first")
  )
paired_test <- wilcox.test(paired$Malignant, paired$`Non-malignant epithelial`, paired = TRUE, exact = FALSE)
malignancy_auc <- bootstrap_auc_by_cluster(
  patient_class, "patient_id", "truth", "GASPS_burden", "Malignant", 1000, 1301
)

roc_points <- function(label, score, positive) {
  thresholds <- c(Inf, sort(unique(score), decreasing = TRUE), -Inf)
  y <- label == positive
  bind_rows(lapply(thresholds, function(threshold) {
    predicted <- score >= threshold
    data.frame(
      FPR = sum(predicted & !y) / sum(!y),
      TPR = sum(predicted & y) / sum(y)
    )
  })) %>% distinct(FPR, TPR)
}
roc_df <- roc_points(patient_class$truth, patient_class$GASPS_burden, "Malignant")

mutation_rows <- list()
mutation_patient_rows <- list()
mutation_stats <- list()
for (gene in c("EGFR", "KRAS", "TP53")) {
  event <- paste0(gene, "__MUT")
  status_column <- paste0(gene, "_mutation")
  candidates <- scored %>%
    filter(cell %in% bundle$mutation_cells, cell_type_predicted == "Epithelial cell malignant") %>%
    transmute(
      cell, patient_id, sample, study, tumor_stage,
      status = .data[[status_column]], score = .data[[event]]
    ) %>%
    filter(status %in% c("mutated", "not mutated"))
  chosen_cells <- unique(unlist(lapply(seq_along(c("mutated", "not mutated")), function(status_index) {
    status <- c("mutated", "not mutated")[status_index]
    sample_ids_balanced(
      candidates %>% filter(.data$status == .env$status),
      "cell", "patient_id", max_mutation_cells_per_group,
      1400 + 10 * match(gene, c("EGFR", "KRAS", "TP53")) + status_index
    )
  }), use.names = FALSE))
  cell_value <- candidates %>%
    filter(cell %in% chosen_cells) %>%
    mutate(gene = gene)
  patient_value <- cell_value %>%
    group_by(patient_id, status) %>%
    summarise(
      score = median(score, na.rm = TRUE),
      study = mode_value(study), tumor_stage = mode_value(tumor_stage),
      n_cells = n(), n_samples = n_distinct(sample), .groups = "drop"
    ) %>%
    arrange(patient_id, desc(n_cells), status) %>%
    distinct(patient_id, .keep_all = TRUE) %>%
    mutate(gene = gene)
  p_value <- if (sum(cell_value$status == "mutated") >= 2 &&
                 sum(cell_value$status == "not mutated") >= 2) {
    wilcox.test(score ~ status, data = cell_value, exact = FALSE)$p.value
  } else NA_real_
  mutation_rows[[gene]] <- cell_value
  mutation_patient_rows[[gene]] <- patient_value
  mutation_stats[[gene]] <- data.frame(
    gene = gene,
    n_mutated_cells = sum(cell_value$status == "mutated"),
    n_wildtype_cells = sum(cell_value$status == "not mutated"),
    n_mutated_patients = sum(patient_value$status == "mutated"),
    n_wildtype_patients = sum(patient_value$status == "not mutated"),
    cell_auc = rank_auc(cell_value$status, cell_value$score, "mutated"),
    donor_auc = rank_auc(patient_value$status, patient_value$score, "mutated"),
    p_value = p_value
  )
}
mutation_df <- bind_rows(mutation_rows)
mutation_patient_df <- bind_rows(mutation_patient_rows)
mutation_stat_df <- bind_rows(mutation_stats) %>%
  mutate(
    fdr = p.adjust(p_value, method = "BH"),
    facet_label = sprintf(
      "%s\n%d MUT / %d WT cells\n%d / %d donors",
      gene, n_mutated_cells, n_wildtype_cells,
      n_mutated_patients, n_wildtype_patients
    )
  )
mutation_df <- mutation_df %>%
  left_join(mutation_stat_df %>% select(gene, facet_label), by = "gene") %>%
  mutate(status_label = factor(
    ifelse(status == "mutated", "Mutated", "WT"), levels = c("WT", "Mutated")
  ))

# Compare each mutated donor separately with the same pooled WT reference for
# that gene. Multiplicity is controlled within gene, and panel E retains only
# mutated donors with BH-FDR < 0.05.
mutation_patient_tests <- bind_rows(lapply(c("EGFR", "KRAS", "TP53"), function(gene) {
  gene_data <- mutation_df %>% filter(.data$gene == .env$gene)
  wt_scores <- gene_data %>% filter(status == "not mutated") %>% pull(score)
  mutated_patients <- gene_data %>%
    filter(status == "mutated") %>%
    distinct(patient_id) %>%
    pull(patient_id)
  bind_rows(lapply(mutated_patients, function(patient) {
    mutated_scores <- gene_data %>%
      filter(status == "mutated", patient_id == patient) %>%
      pull(score)
    data.frame(
      gene = gene,
      patient_id = patient,
      n_mutated_cells = length(mutated_scores),
      n_wildtype_cells = length(wt_scores),
      mutated_median = median(mutated_scores, na.rm = TRUE),
      wildtype_median = median(wt_scores, na.rm = TRUE),
      p_value = if (length(mutated_scores) >= 2 && length(wt_scores) >= 2) {
        wilcox.test(mutated_scores, wt_scores, exact = FALSE)$p.value
      } else NA_real_
    )
  })) %>%
    mutate(fdr = p.adjust(p_value, method = "BH"))
}))

significant_mutation_patients <- mutation_patient_tests %>%
  filter(!is.na(fdr), fdr < 0.05)
significant_mutation_genes <- significant_mutation_patients %>% distinct(gene)
mutation_panel_df <- bind_rows(
  mutation_df %>%
    filter(status == "not mutated") %>%
    semi_join(significant_mutation_genes, by = "gene"),
  mutation_df %>%
    filter(status == "mutated") %>%
    semi_join(
      significant_mutation_patients %>% distinct(gene, patient_id),
      by = c("gene", "patient_id")
    )
) %>%
  left_join(
    significant_mutation_patients %>% select(gene, patient_id, fdr),
    by = c("gene", "patient_id")
  ) %>%
  mutate(
    group_type = ifelse(status == "mutated", "Mutated patient", "Pooled WT"),
    patient_short = sub("^[^_]+_[^_]+_[0-9]{4}_", "", patient_id),
    group_label = ifelse(
      status == "mutated",
      sprintf("%s\nq=%s", patient_short, formatC(fdr, format = "g", digits = 2)),
      "WT"
    )
  )
mutation_facet_labels <- mutation_panel_df %>%
  group_by(gene) %>%
  summarise(
    n_wt = sum(status == "not mutated"),
    n_significant = n_distinct(patient_id[status == "mutated"]),
    .groups = "drop"
  ) %>%
  mutate(panel_label = sprintf(
    "%s\n%d significant MUT | WT n=%d",
    gene, n_significant, n_wt
  ))
mutation_panel_df <- mutation_panel_df %>%
  left_join(mutation_facet_labels, by = "gene") %>%
  mutate(group_label = factor(group_label, levels = c(
    "WT", unique(as.character(group_label[group_type == "Mutated patient"]))
  )))

# Preserve each donor's paired malignant-versus-non-malignant difference for
# every GASPS signature so panel D displays patient-level, signature-specific
# effects rather than an aggregate burden.
patient_event_class <- validation %>%
  group_by(patient_id, truth) %>%
  summarise(across(all_of(events), ~median(.x, na.rm = TRUE)), .groups = "drop") %>%
  pivot_longer(all_of(events), names_to = "event", values_to = "score")
patient_signature_deltas <- patient_event_class %>%
  pivot_wider(names_from = truth, values_from = score) %>%
  filter(!is.na(Malignant), !is.na(`Non-malignant epithelial`)) %>%
  mutate(delta = Malignant - `Non-malignant epithelial`)
patient_signature_stats <- patient_signature_deltas %>%
  group_by(event) %>%
  summarise(
    n_patients = n(),
    median_delta = median(delta),
    p_value = wilcox.test(
      Malignant, `Non-malignant epithelial`, paired = TRUE, exact = FALSE
    )$p.value,
    .groups = "drop"
  ) %>%
  mutate(
    fdr = p.adjust(p_value, method = "BH"),
    event_label = gsub("__", " ", event, fixed = TRUE),
    axis_label = sprintf("%s  (n=%d, FDR=%.2g)", event_label, n_patients, fdr)
  )
patient_signature_deltas <- patient_signature_deltas %>%
  left_join(patient_signature_stats %>% select(event, axis_label), by = "event")

write_tsv(validation, file.path(table_dir, "Figure1AB_cell_scores.tsv"))
write_tsv(patient_class, file.path(table_dir, "Figure1C_patient_malignancy_validation.tsv"))
write_tsv(paired, file.path(table_dir, "Figure1C_patient_paired_differences.tsv"))
write_tsv(patient_signature_deltas, file.path(table_dir, "Figure1D_patient_signature_differences.tsv"))
write_tsv(patient_signature_stats, file.path(table_dir, "Figure1D_patient_signature_statistics.tsv"))
unlink(file.path(table_dir, c(
  "Figure1E_mutation_validation.tsv",
  "Figure1E_mutation_validation_matched.tsv"
)))
mutation_df_output <- mutation_df %>%
  mutate(facet_label = gsub("[\r\n]+", " | ", facet_label))
mutation_stat_output <- mutation_stat_df %>%
  mutate(facet_label = gsub("[\r\n]+", " | ", facet_label))
write_tsv(mutation_df_output, file.path(table_dir, "Figure1E_mutation_validation_cells.tsv"))
write_tsv(mutation_patient_df, file.path(table_dir, "Figure1E_mutation_validation_patients.tsv"))
write_tsv(mutation_stat_output, file.path(table_dir, "Figure1E_mutation_statistics.tsv"))
write_tsv(mutation_patient_tests, file.path(table_dir, "Figure1E_mutated_patient_vs_WT_tests.tsv"))
write_tsv(data.frame(
  endpoint = "malignant_vs_nonmalignant_overall_burden",
  auc = malignancy_auc["auc"],
  ci_low = malignancy_auc["low"],
  ci_high = malignancy_auc["high"],
  p_value = paired_test$p.value,
  n_patients = nrow(paired)
), file.path(table_dir, "Figure1_statistics.tsv"))

state_colours <- c(
  "Malignant" = "#E83E8C", "Non-malignant epithelial" = "#13294B",
  "Predicted malignant" = "#E83E8C", "Predicted non-malignant" = "#13294B",
  "GASPS-high state" = "#E83E8C", "GASPS-low state" = "#13294B",
  "Major putative CNV clone" = "#E83E8C",
  "Minor putative CNV subclone" = "#13294B"
)
prediction_colours <- c(
  "Predicted malignant" = "#D55E00",
  "Predicted non-malignant" = "#0072B2"
)
method_colours <- c("GASPS" = "#D55E00", "inferCNV" = "#0072B2")
annotation_positions <- validation %>%
  filter(!is.na(UMAP_1), !is.na(UMAP_2)) %>%
  group_by(truth) %>%
  summarise(UMAP_1 = median(UMAP_1), UMAP_2 = median(UMAP_2), .groups = "drop") %>%
  mutate(direct_label = ifelse(truth == "Malignant", "Malignant", "Non-malignant"))
p_a <- ggplot(validation, aes(UMAP_1, UMAP_2, colour = truth)) +
  geom_point(size = 0.22, alpha = 0.55) +
  geom_label(
    data = annotation_positions,
    aes(UMAP_1, UMAP_2, label = direct_label), inherit.aes = FALSE,
    size = 2.5, label.size = 0.2, fill = "white", alpha = 0.85
  ) +
  scale_colour_manual(values = state_colours, guide = "none") +
  coord_equal() + labs(title = "A  Atlas annotation", colour = NULL) +
  paper_theme() + theme(axis.text = element_blank(), axis.ticks = element_blank(), axis.title = element_blank())

infercnv_umap_path <- file.path(table_dir, "Figure1BC_GASPS_inferCNV_same_UMAP.tsv")
infercnv_metric_path <- file.path(table_dir, "Figure1C_GASPS_inferCNV_comparison.tsv")
malignancy_prediction_path <- file.path(
  table_dir, "Figure1ABC_GASPS_inferCNV_malignancy_same_UMAP.tsv"
)
malignancy_metric_path <- file.path(
  table_dir, "Figure1C_GASPS_inferCNV_malignancy_AUC.tsv"
)
if (file.exists(malignancy_prediction_path) && file.exists(malignancy_metric_path)) {
  malignancy_comparison <- readr::read_tsv(
    malignancy_prediction_path, show_col_types = FALSE
  ) %>% filter(!is.na(UMAP_1), !is.na(UMAP_2))
  malignancy_metrics <- readr::read_tsv(
    malignancy_metric_path, show_col_types = FALSE
  )
  umap_x <- range(malignancy_comparison$UMAP_1, finite = TRUE)
  umap_y <- range(malignancy_comparison$UMAP_2, finite = TRUE)
  truth_labels <- malignancy_comparison %>%
    group_by(truth) %>%
    summarise(UMAP_1 = median(UMAP_1), UMAP_2 = median(UMAP_2), .groups = "drop") %>%
    mutate(direct_label = ifelse(truth == "Malignant", "Malignant", "Non-malignant"))
  gasps_auc <- malignancy_metrics %>% filter(method == "GASPS") %>% pull(auc)
  infercnv_auc <- malignancy_metrics %>% filter(method == "inferCNV") %>% pull(auc)

  p_a <- ggplot(
    malignancy_comparison %>% arrange(truth == "Malignant"),
    aes(UMAP_1, UMAP_2, colour = truth)
  ) +
    geom_point(size = 0.42, alpha = 0.7) +
    geom_label(
      data = truth_labels,
      aes(UMAP_1, UMAP_2, label = direct_label), inherit.aes = FALSE,
      size = 2.4, label.size = 0.2, fill = "white", alpha = 0.9
    ) +
    scale_colour_manual(values = state_colours, guide = "none") +
    coord_equal(xlim = umap_x, ylim = umap_y, expand = FALSE) +
    labs(
      title = "A  Atlas labels",
      subtitle = sprintf(
        "%d malignant + %d non-malignant cells",
        sum(malignancy_comparison$truth == "Malignant"),
        sum(malignancy_comparison$truth == "Non-malignant epithelial")
      )
    ) +
    paper_theme() +
    theme(axis.text = element_blank(), axis.ticks = element_blank(), axis.title = element_blank())

  p_b <- ggplot(
    malignancy_comparison %>% arrange(GASPS_prediction == "Predicted malignant"),
    aes(UMAP_1, UMAP_2, colour = GASPS_prediction)
  ) +
    geom_point(size = 0.42, alpha = 0.7) +
    scale_colour_manual(
      values = prediction_colours, name = NULL,
      breaks = c("Predicted malignant", "Predicted non-malignant")
    ) +
    coord_equal(xlim = umap_x, ylim = umap_y, expand = FALSE) +
    labs(
      title = "B  GASPS malignancy prediction",
      subtitle = sprintf("Patient-cross-fitted | AUC %.2f", gasps_auc)
    ) +
    paper_theme() +
    theme(
      axis.text = element_blank(), axis.ticks = element_blank(), axis.title = element_blank(),
      legend.position = "bottom"
    )

  p_c_map <- ggplot(
    malignancy_comparison %>% arrange(inferCNV_prediction == "Predicted malignant"),
    aes(UMAP_1, UMAP_2, colour = inferCNV_prediction)
  ) +
    geom_point(size = 0.42, alpha = 0.7) +
    scale_colour_manual(
      values = prediction_colours, name = NULL,
      breaks = c("Predicted malignant", "Predicted non-malignant")
    ) +
    coord_equal(xlim = umap_x, ylim = umap_y, expand = FALSE) +
    labs(
      title = "C  inferCNV and GASPS benchmark",
      subtitle = sprintf("Same cells/UMAP | inferCNV AUC %.2f", infercnv_auc)
    ) +
    paper_theme() +
    theme(
      axis.text = element_blank(), axis.ticks = element_blank(), axis.title = element_blank(),
      legend.position = "none"
    )
  comparison_roc <- bind_rows(
    roc_points(
      malignancy_comparison$truth, malignancy_comparison$GASPS_burden, "Malignant"
    ) %>% mutate(method = "GASPS"),
    roc_points(
      malignancy_comparison$truth, malignancy_comparison$inferCNV_deviation, "Malignant"
    ) %>% mutate(method = "inferCNV")
  ) %>%
    mutate(method = factor(method, levels = c("GASPS", "inferCNV")))
  roc_labels <- setNames(
    sprintf("%s (AUC %.2f)", malignancy_metrics$method, malignancy_metrics$auc),
    malignancy_metrics$method
  )
  p_c_metric <- ggplot(comparison_roc, aes(FPR, TPR, colour = method)) +
    geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey65", linewidth = 0.3) +
    geom_path(linewidth = 0.8) +
    scale_colour_manual(values = method_colours, labels = roc_labels, name = NULL) +
    scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1)) +
    scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1)) +
    coord_equal() +
    labs(x = "False-positive rate", y = "True-positive rate") +
    paper_theme(base_size = 8) +
    theme(
      plot.title = element_blank(), plot.subtitle = element_blank(),
      legend.position = "bottom"
    )
  p_c <- p_c_map / p_c_metric + plot_layout(heights = c(3.5, 1.5))
} else if (file.exists(infercnv_umap_path) && file.exists(infercnv_metric_path)) {
  comparison_umap <- readr::read_tsv(infercnv_umap_path, show_col_types = FALSE) %>%
    filter(!is.na(UMAP_1), !is.na(UMAP_2))
  comparison_metrics <- readr::read_tsv(infercnv_metric_path, show_col_types = FALSE)
  umap_x <- range(comparison_umap$UMAP_1, finite = TRUE)
  umap_y <- range(comparison_umap$UMAP_2, finite = TRUE)
  gasps_silhouette <- comparison_metrics %>%
    filter(method == "GASPS", metric == "UMAP silhouette") %>% pull(value)
  infercnv_silhouette <- comparison_metrics %>%
    filter(method == "inferCNV", metric == "UMAP silhouette") %>% pull(value)
  concordance_auc <- comparison_metrics %>%
    filter(metric == "Concordance AUC") %>% pull(value)
  partition_ari <- comparison_metrics %>%
    filter(metric == "Adjusted Rand index") %>% pull(value)
  comparison_sample <- sub("^.*_", "", unique(comparison_umap$sample)[1])
  gasps_labels <- comparison_umap %>%
    group_by(GASPS_state) %>%
    summarise(UMAP_1 = median(UMAP_1), UMAP_2 = median(UMAP_2), .groups = "drop")

  p_b <- ggplot(
    comparison_umap %>% arrange(GASPS_state == "GASPS-high state"),
    aes(UMAP_1, UMAP_2, colour = GASPS_state)
  ) +
    geom_point(size = 0.72, alpha = 0.82) +
    geom_label(
      data = gasps_labels, aes(label = GASPS_state),
      size = 2.35, label.size = 0.2, fill = "white", alpha = 0.9,
      show.legend = FALSE
    ) +
    scale_colour_manual(values = state_colours, name = NULL) +
    coord_equal(xlim = umap_x, ylim = umap_y, expand = FALSE) +
    labs(
      title = "B  GASPS states on atlas UMAP",
      subtitle = sprintf(
        "%s | n = %d cells | silhouette %.2f",
        comparison_sample, nrow(comparison_umap), gasps_silhouette
      )
    ) +
    paper_theme() +
    theme(
      axis.text = element_blank(), axis.ticks = element_blank(), axis.title = element_blank(),
      legend.position = "none"
    )

  p_c_map <- ggplot(
    comparison_umap %>% arrange(clone_class == "Major putative CNV clone"),
    aes(UMAP_1, UMAP_2, colour = clone_class)
  ) +
    geom_point(size = 0.72, alpha = 0.82) +
    scale_colour_manual(
      values = state_colours, name = NULL,
      breaks = c("Major putative CNV clone", "Minor putative CNV subclone"),
      labels = c("Major CNV state", "Minor CNV state")
    ) +
    coord_equal(xlim = umap_x, ylim = umap_y, expand = FALSE) +
    labs(
      title = "C  inferCNV states on the same UMAP",
      subtitle = sprintf("Concordance AUC %.2f | ARI %.2f", concordance_auc, partition_ari)
    ) +
    paper_theme() +
    theme(
      axis.text = element_blank(), axis.ticks = element_blank(), axis.title = element_blank(),
      legend.position = "bottom"
    )
  separation_df <- data.frame(
    method = factor(c("GASPS", "inferCNV"), levels = c("GASPS", "inferCNV")),
    silhouette = c(gasps_silhouette, infercnv_silhouette)
  )
  metric_lower <- min(0, separation_df$silhouette, na.rm = TRUE)
  metric_upper <- max(0.15, 1.4 * separation_df$silhouette, na.rm = TRUE)
  p_c_metric <- ggplot(separation_df, aes(method, silhouette, fill = method)) +
    geom_hline(yintercept = 0, colour = "grey65", linewidth = 0.3) +
    geom_col(width = 0.58) +
    geom_text(aes(label = sprintf("%.2f", silhouette)), vjust = -0.35, size = 2.6) +
    scale_fill_manual(values = c("GASPS" = "#E83E8C", "inferCNV" = "#13294B"), guide = "none") +
    scale_y_continuous(
      limits = c(metric_lower, metric_upper), breaks = scales::breaks_pretty(n = 3)
    ) +
    labs(x = NULL, y = "UMAP silhouette") +
    paper_theme(base_size = 8) +
    theme(plot.title = element_blank(), plot.subtitle = element_blank())
  p_c <- p_c_map / p_c_metric + plot_layout(heights = c(3.1, 1.0))
} else {
  p_b <- ggplot(validation, aes(UMAP_1, UMAP_2, colour = GASPS_burden)) +
    geom_point(size = 0.24, alpha = 0.65) +
    scale_colour_gradient(low = "#13294B", high = "#E83E8C") +
    coord_equal() + labs(title = "B  Cross-fitted GASPS", colour = "Score") +
    paper_theme() + theme(
      axis.text = element_blank(), axis.ticks = element_blank(), axis.title = element_blank(),
      legend.position = "bottom"
    )

  p_c <- ggplot(roc_df, aes(FPR, TPR)) +
    geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey60") +
    geom_path(linewidth = 0.8, colour = "#13294B") +
    coord_equal() +
    labs(
      title = "C  Malignant discrimination",
      subtitle = sprintf("Patient-block bootstrap AUC %.2f (95%% CI %.2f–%.2f)",
                         malignancy_auc["auc"], malignancy_auc["low"], malignancy_auc["high"]),
      x = "False-positive rate", y = "True-positive rate"
    ) + paper_theme()
}

p_d <- ggplot(patient_signature_deltas, aes(delta, reorder(axis_label, delta, FUN = median))) +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey55", linewidth = 0.4) +
  geom_boxplot(
    width = 0.62, outlier.shape = 21, outlier.size = 1.2,
    fill = "#B39DDB", colour = "#4A2870", linewidth = 0.45
  ) +
  labs(
    title = "D  Patient-level malignant enrichment by signature",
    subtitle = "Boxplots summarize donor-level deltas; labels report paired Wilcoxon BH-FDR",
    x = "Delta score (malignant - non-malignant epithelial)", y = NULL
  ) + paper_theme()

# Use separate plots rather than a horizontal facet grid: ggplot2 shares the
# y scale across all facets in one row, whereas each mutation signature needs
# its own interpretable score range and axis label.
signature_score_labels <- c(
  EGFR = "EGFR sig score",
  KRAS = "KRAS sig score",
  TP53 = "TP53 sig score"
)

make_mutation_signature_plot <- function(gene) {
  gene_data <- mutation_df %>% filter(.data$gene == .env$gene)
  score_range <- range(gene_data$score, na.rm = TRUE)
  score_span <- diff(score_range)
  if (!is.finite(score_span) || score_span == 0) score_span <- 1
  annotation <- mutation_stat_df %>%
    filter(.data$gene == .env$gene) %>%
    transmute(
      x = 1.5,
      y = score_range[2] + 0.08 * score_span,
      label = sprintf("Cell-level Wilcoxon P = %.2g", p_value)
    )

  ggplot(gene_data, aes(status_label, score, fill = status_label, colour = status_label)) +
    geom_violin(trim = FALSE, linewidth = 0.4, alpha = 0.24) +
    geom_boxplot(
      width = 0.16, outlier.shape = NA, colour = "grey25",
      linewidth = 0.35, alpha = 0.9
    ) +
    geom_jitter(width = 0.13, height = 0, size = 0.65, alpha = 0.55) +
    geom_text(
      data = annotation, aes(x = x, y = y, label = label),
      inherit.aes = FALSE, size = 2.7
    ) +
    scale_fill_manual(values = c("WT" = "#4C8ED9", "Mutated" = "#E64B35"), guide = "none") +
    scale_colour_manual(values = c("WT" = "#4C8ED9", "Mutated" = "#E64B35"), guide = "none") +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.18))) +
    labs(
      title = mutation_stat_df$facet_label[match(gene, mutation_stat_df$gene)],
      x = NULL, y = unname(signature_score_labels[[gene]])
    ) +
    paper_theme() +
    theme(axis.text.x = element_text(size = 7))
}

# Balanced, gene-wise WT-versus-mutated cell distributions. Each panel has an
# independent y axis so the EGFR, KRAS, and TP53 signatures can be read at
# their natural score scales.
p_e <- wrap_plots(
  lapply(names(signature_score_labels), make_mutation_signature_plot), nrow = 1
) +
  plot_annotation(
    title = "E  Mutation-signature specificity across atlas cells",
    subtitle = "Up to 1,000 LUAD primary/metastatic tumor cells per group, balanced across donors; cell-level Wilcoxon tests"
  )

standalone_panels <- list(
  Figure1A_atlas_annotation = list(plot = p_a, width = 5.0, height = 4.5),
  Figure1B_cross_fitted_GASPS = list(plot = p_b, width = 5.0, height = 4.5),
  Figure1C_malignant_discrimination = list(plot = p_c, width = 5.5, height = 7.0),
  Figure1D_patient_signature_enrichment = list(plot = p_d, width = 8.0, height = 5.2),
  Figure1E_mutation_signature_specificity = list(plot = p_e, width = 13.0, height = 6.0)
)
obsolete_figure_stems <- file.path(
  figure_dir, c("Figure1F_intratumor_GASPS_states", "Figure1G_stage_association")
)
unlink(as.vector(outer(obsolete_figure_stems, c(".pdf", ".png", ".tiff"), paste0)))
unlink(file.path(table_dir, c(
  "Figure1F_putative_clone_heatmap.tsv", "Figure1F_putative_clone_summary.tsv",
  "Figure1G_stage_signature_scores.tsv", "Figure1G_stage_signature_statistics.tsv"
)))
for (panel_name in names(standalone_panels)) {
  panel <- standalone_panels[[panel_name]]
  save_paper_figure(
    panel$plot, file.path(figure_dir, panel_name), panel$width, panel$height
  )
}

figure <- p_a + p_b + p_c + p_d + p_e +
  plot_layout(
    design = "
ABC
DDD
EEE
",
    heights = c(1.55, 0.8, 1.25)
  ) +
  plot_annotation(
    title = "Figure 1 | GASPS validation in lung-cancer single-cell transcriptomes",
    subtitle = "Patient-level cross-fitting prevents label leakage; GASPS and inferCNV use the same benchmark cells"
  )
save_paper_figure(figure, file.path(figure_dir, "Figure1_single_cell_GASPS_validation"), 13.2, 12.0)

writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo_single_cell.txt"))
message("Single-cell validation complete: ", figure_dir)
