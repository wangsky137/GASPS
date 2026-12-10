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
  library(SpaCET)
  library(data.table)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(patchwork)
})
source(file.path(script_dir, "gasps_validation_common.R"))

options(stringsAsFactors = FALSE)
set.seed(20260810)

spatial_input <- Sys.getenv("GASPS_SPATIAL_INPUT", file.path(root, "E-MTAB-13530"))
regulator_path <- required_input("GASPS_REGULATORS")
base_sc_path <- required_input("GASPS_BASE_SC")
weight_path <- Sys.getenv(
  "GASPS_SPATIAL_WEIGHTS",
  file.path(root, "gasps_validation/cache/single_cell_patient_tfidf_weights_for_spatial.rds")
)
clinical_path <- Sys.getenv(
  "GASPS_CLINICAL",
  file.path(root, "article_metadata/clinical_metadata.tsv")
)
permutations <- as.integer(Sys.getenv("GASPS_SPATIAL_PERM", "100"))
workers <- as.integer(Sys.getenv("GASPS_WORKERS", "12"))
max_sections <- as.integer(Sys.getenv("GASPS_SPATIAL_MAX_SECTIONS", "0"))
max_spots_per_region <- as.integer(Sys.getenv("GASPS_SPATIAL_SPOTS_PER_REGION", "1000"))
representative_requested <- Sys.getenv("GASPS_REPRESENTATIVE_SECTION", "")

sample_rows_balanced <- function(data, group_column, maximum, seed) {
  set.seed(seed)
  groups <- split(seq_len(nrow(data)), data[[group_column]], drop = TRUE)
  groups <- lapply(groups, function(rows) rows[sample.int(length(rows))])
  offsets <- setNames(rep(1L, length(groups)), names(groups))
  selected <- integer()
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

out_dir <- file.path(root, "gasps_validation")
figure_dir <- file.path(out_dir, "figures")
table_dir <- file.path(out_dir, "source_data")
cache_dir <- file.path(out_dir, "cache/spatial")
prepared_dir <- Sys.getenv(
  "GASPS_SPATIAL_WORKDIR",
  file.path(out_dir, "spatial_prepared")
)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(prepared_dir, recursive = TRUE, showWarnings = FALSE)

if (!file.exists(weight_path)) {
  stop("Single-cell-derived TF-IDF weights not found. Run 01_single_cell_gasps_validation.R first: ", weight_path)
}

events <- c(
  "EGFR__MUT", "KRAS__MUT", "STK11__MUT", "TP53__MUT",
  "MYC__AMP", "NKX2.1__AMP", "EGFR__AMP", "CDKN2A__DEL"
)
weights <- readRDS(weight_path)
regulators <- prepare_weighted_regulators(read_gasps_regulators(regulator_path, events), weights)

clinical <- fread(clinical_path, data.table = FALSE, check.names = FALSE) %>%
  transmute(
    patient = paste0("P", sub("Patient ", "", `Patient number`, fixed = TRUE)),
    sex = Sex,
    age_range = `Age range`,
    histology = `Broad cancer`,
    cancer_type = `Cancer type`,
    stage = Stage,
    stage_number = stage_number(Stage),
    smoking = `Smoking history`
  )

h5_files <- list.files(
  spatial_input, pattern = "-filtered_feature_bc_matrix\\.h5$",
  full.names = TRUE
)
sample_ids <- sub("-filtered_feature_bc_matrix\\.h5$", "", basename(h5_files))
sample_table <- data.frame(sample_id = sample_ids, h5 = h5_files) %>%
  mutate(
    patient = sub("_.*$", "", sample_id),
    tissue = ifelse(grepl("_T", sample_id), "Tumor",
                    ifelse(grepl("_B", sample_id), "Background", "Other")),
    spatial_tar = file.path(spatial_input, paste0(sample_id, "-spatial.tar"))
  ) %>%
  left_join(clinical, by = "patient") %>%
  filter(tissue == "Tumor", histology == "LUAD", file.exists(spatial_tar)) %>%
  arrange(patient, sample_id)

if (!nrow(sample_table)) {
  stop(
    "No complete LUAD tumor Visium sections were found. Expected paired *-filtered_feature_bc_matrix.h5 ",
    "and *-spatial.tar files under ", spatial_input
  )
}
if (max_sections > 0) sample_table <- head(sample_table, max_sections)
message("Analyzing ", nrow(sample_table), " LUAD tumor sections from ",
        length(unique(sample_table$patient)), " patients")

prepare_visium_directory <- function(sample_id, h5, spatial_tar) {
  destination <- file.path(prepared_dir, sample_id)
  spatial_destination <- file.path(destination, "spatial")
  dir.create(destination, recursive = TRUE, showWarnings = FALSE)
  h5_destination <- file.path(destination, "filtered_feature_bc_matrix.h5")
  if (!file.exists(h5_destination)) {
    if (!file.symlink(normalizePath(h5), h5_destination)) file.copy(h5, h5_destination)
  }
  required_spatial <- file.path(spatial_destination, "scalefactors_json.json")
  if (!file.exists(required_spatial)) {
    dir.create(spatial_destination, recursive = TRUE, showWarnings = FALSE)
    utils::untar(spatial_tar, exdir = destination)
    if (!file.exists(required_spatial)) {
      scale_candidates <- list.files(
        destination, pattern = "^scalefactors_json\\.json$",
        recursive = TRUE, full.names = TRUE, include.dirs = FALSE
      )
      if (length(scale_candidates)) {
        extracted_directory <- dirname(scale_candidates[1])
        extracted_files <- list.files(extracted_directory, full.names = TRUE, include.dirs = FALSE)
        copied <- file.copy(
          extracted_files,
          file.path(spatial_destination, basename(extracted_files)),
          overwrite = TRUE
        )
        if (!all(copied)) warning("Some spatial image files could not be copied for ", sample_id)
      }
    }
  }
  if (!file.exists(required_spatial)) stop("Could not assemble Space Ranger directory for ", sample_id)
  destination
}

analyze_section <- function(row) {
  sample_id <- row$sample_id
  cache_path <- file.path(cache_dir, paste0(sample_id, "_SpaCET_GASPS.rds"))
  if (file.exists(cache_path)) {
    message("Using cached spatial result: ", sample_id)
    return(readRDS(cache_path))
  }
  message("SpaCET + GASPS: ", sample_id)
  data_path <- prepare_visium_directory(sample_id, row$h5, row$spatial_tar)
  object <- create.SpaCET.object.10X(
    dataPath = data_path, platform = "Visium", organism = "human"
  )
  object <- SpaCET.quality.control(object, min.genes = 200)
  object <- SpaCET.deconvolution(object, cancerType = "LUAD", coreNo = workers)
  object <- SpaCET.identify.interface(object, Malignant = "Malignant", MalignantCutoff = 0.5)

  gasps <- run_gasps_scores(
    object@input$counts, regulators, base_sc_path,
    permutations = permutations, workers = workers,
    seed = 2200 + match(sample_id, sample_table$sample_id)
  )
  coordinates <- as.data.frame(object@input$spotCoordinates)
  coordinates$spot <- rownames(coordinates)
  malignant <- object@results$deconvolution$propMat["Malignant", coordinates$spot]
  region <- object@results$CCI$interface["Interface", coordinates$spot]
  spot_data <- coordinates %>%
    mutate(
      sample_id = sample_id,
      patient = row$patient,
      stage = row$stage,
      stage_number = row$stage_number,
      histology = row$histology,
      SpaCET_malignant = as.numeric(malignant),
      SpaCET_region = factor(as.character(region), levels = c("Stroma", "Interface", "Tumor")),
      GASPS_burden = as.numeric(gasps$burden[spot])
    )
  for (event in colnames(gasps$z)) spot_data[[event]] <- gasps$z[spot_data$spot, event]

  correlation <- suppressWarnings(cor(
    spot_data$SpaCET_malignant, spot_data$GASPS_burden,
    method = "spearman", use = "complete.obs"
  ))
  region_summary <- spot_data %>%
    group_by(SpaCET_region) %>%
    summarise(n_spots = n(), median_GASPS = median(GASPS_burden), .groups = "drop")
  tumor_median <- region_summary$median_GASPS[region_summary$SpaCET_region == "Tumor"]
  stroma_median <- region_summary$median_GASPS[region_summary$SpaCET_region == "Stroma"]
  section_stats <- data.frame(
    sample_id = sample_id, patient = row$patient, stage = row$stage,
    stage_number = row$stage_number, histology = row$histology,
    n_spots = nrow(spot_data), spearman_rho = correlation,
    tumor_median_GASPS = ifelse(length(tumor_median), tumor_median, NA_real_),
    stroma_median_GASPS = ifelse(length(stroma_median), stroma_median, NA_real_)
  ) %>% mutate(tumor_stroma_delta = tumor_median_GASPS - stroma_median_GASPS)
  result <- list(object = object, spots = spot_data, stats = section_stats, region = region_summary)
  saveRDS(result, cache_path, compress = FALSE)
  result
}

results <- lapply(seq_len(nrow(sample_table)), function(index) {
  analyze_section(as.list(sample_table[index, , drop = FALSE]))
})
spot_df <- bind_rows(lapply(results, `[[`, "spots"))
section_stats <- bind_rows(lapply(results, `[[`, "stats"))
region_stats <- bind_rows(lapply(results, function(value) {
  value$region %>% mutate(sample_id = value$stats$sample_id, patient = value$stats$patient)
}))

patient_stats <- section_stats %>%
  group_by(patient, stage, stage_number, histology) %>%
  summarise(
    n_sections = n(), spearman_rho = median(spearman_rho, na.rm = TRUE),
    tumor_stroma_delta = median(tumor_stroma_delta, na.rm = TRUE),
    tumor_GASPS = median(tumor_median_GASPS, na.rm = TRUE), .groups = "drop"
  )
rho_test <- if (sum(is.finite(patient_stats$spearman_rho)) >= 3) {
  wilcox.test(patient_stats$spearman_rho, mu = 0, alternative = "greater", exact = FALSE)
} else NULL
delta_test <- if (sum(is.finite(patient_stats$tumor_stroma_delta)) >= 3) {
  wilcox.test(patient_stats$tumor_stroma_delta, mu = 0, alternative = "greater", exact = FALSE)
} else NULL

write_tsv(spot_df, file.path(table_dir, "Figure2_spot_scores.tsv"))
write_tsv(section_stats, file.path(table_dir, "Figure2_section_statistics.tsv"))
write_tsv(region_stats, file.path(table_dir, "Figure2_region_statistics.tsv"))
write_tsv(patient_stats, file.path(table_dir, "Figure2_patient_statistics.tsv"))

representative <- if (nzchar(representative_requested) && representative_requested %in% section_stats$sample_id) {
  representative_requested
} else {
  section_stats$sample_id[which.max(section_stats$n_spots)]
}
representative_spots <- spot_df %>% filter(sample_id == representative)
representative_stat <- section_stats %>% filter(sample_id == representative)
representative_fit_data <- representative_spots %>%
  filter(is.finite(SpaCET_malignant), is.finite(GASPS_burden))
figure2d_xy_data <- representative_fit_data %>%
  transmute(
    spot, sample_id, SpaCET_region,
    x_SpaCET_malignant_fraction = SpaCET_malignant,
    y_GASPS_burden = GASPS_burden
  )
write_tsv(figure2d_xy_data, file.path(table_dir, "Figure2D_xy_data.tsv"))
representative_curve_fit <- if (
  nrow(representative_fit_data) >= 3 &&
  dplyr::n_distinct(representative_fit_data$SpaCET_malignant) >= 6
) {
  mgcv::gam(
    GASPS_burden ~ s(SpaCET_malignant, bs = "cs", k = 6),
    data = representative_fit_data, method = "REML"
  )
} else NULL
if (is.null(representative_curve_fit)) {
  figure2d_curve <- data.frame(
    SpaCET_malignant = numeric(), fitted_burden = numeric(),
    ci_low = numeric(), ci_high = numeric()
  )
  figure2d_curve_stats <- data.frame(
    sample_id = representative, model = "GAM cubic regression spline",
    outcome = "GASPS_burden", predictor = "SpaCET_malignant",
    n_spots = nrow(representative_fit_data), effective_degrees_freedom = NA_real_,
    reference_degrees_freedom = NA_real_, f_statistic = NA_real_,
    p_value = NA_real_, deviance_explained = NA_real_
  )
  figure2d_curve_label <- "GAM smooth parameters unavailable"
} else {
  curve_x <- seq(
    min(representative_fit_data$SpaCET_malignant),
    max(representative_fit_data$SpaCET_malignant), length.out = 201
  )
  curve_prediction <- predict(
    representative_curve_fit,
    newdata = data.frame(SpaCET_malignant = curve_x),
    type = "response", se.fit = TRUE
  )
  figure2d_curve <- data.frame(
    SpaCET_malignant = curve_x,
    fitted_burden = as.numeric(curve_prediction$fit),
    ci_low = as.numeric(curve_prediction$fit - 1.96 * curve_prediction$se.fit),
    ci_high = as.numeric(curve_prediction$fit + 1.96 * curve_prediction$se.fit)
  )
  curve_summary <- summary(representative_curve_fit)
  smooth_table <- curve_summary$s.table[1, , drop = FALSE]
  smooth_p <- unname(smooth_table[1, "p-value"])
  smooth_p_label <- if (is.na(smooth_p)) {
    "P = NA"
  } else if (smooth_p < 2.2e-16) {
    "P < 2.2e-16"
  } else {
    sprintf("P = %.2g", smooth_p)
  }
  figure2d_curve_stats <- data.frame(
    sample_id = representative, model = "GAM cubic regression spline",
    outcome = "GASPS_burden", predictor = "SpaCET_malignant",
    n_spots = nrow(representative_fit_data),
    effective_degrees_freedom = unname(smooth_table[1, "edf"]),
    reference_degrees_freedom = unname(smooth_table[1, "Ref.df"]),
    f_statistic = unname(smooth_table[1, "F"]),
    p_value = smooth_p, deviance_explained = curve_summary$dev.expl
  )
  figure2d_curve_label <- sprintf(
    "GAM smooth: edf = %.2f, F = %.1f, %s",
    figure2d_curve_stats$effective_degrees_freedom,
    figure2d_curve_stats$f_statistic, smooth_p_label
  )
}
write_tsv(figure2d_curve_stats, file.path(table_dir, "Figure2D_nonlinear_fit.tsv"))
write_tsv(figure2d_curve, file.path(table_dir, "Figure2D_nonlinear_fit_curve.tsv"))
spatial_regions <- c("Stroma", "Interface", "Tumor")
region_plot_spots <- bind_rows(lapply(seq_along(spatial_regions), function(region_index) {
  region <- spatial_regions[region_index]
  candidates <- spot_df %>% filter(as.character(SpaCET_region) == region)
  selected <- sample_rows_balanced(
    candidates, "sample_id", max_spots_per_region, 2500 + region_index
  )
  candidates[selected, , drop = FALSE]
})) %>%
  mutate(SpaCET_region = factor(as.character(SpaCET_region), levels = spatial_regions))
spot_region_stats <- region_plot_spots %>%
  group_by(SpaCET_region) %>%
  summarise(
    n_spots = n(), n_sections = n_distinct(sample_id),
    n_patients = n_distinct(patient), median_GASPS = median(GASPS_burden),
    .groups = "drop"
  )
tumor_stroma_spots <- region_plot_spots %>%
  filter(SpaCET_region %in% c("Stroma", "Tumor")) %>%
  mutate(SpaCET_region = droplevels(SpaCET_region))
spot_region_p <- if (sum(tumor_stroma_spots$SpaCET_region == "Tumor") >= 2 &&
                       sum(tumor_stroma_spots$SpaCET_region == "Stroma") >= 2) {
  wilcox.test(GASPS_burden ~ SpaCET_region, data = tumor_stroma_spots, exact = FALSE)$p.value
} else NA_real_
spot_region_comparison <- data.frame(
  comparison = "Tumor vs Stroma",
  unit = "spatial spot",
  test = "two-sided Wilcoxon rank-sum",
  p_value = spot_region_p,
  n_tumor = sum(tumor_stroma_spots$SpaCET_region == "Tumor"),
  n_stroma = sum(tumor_stroma_spots$SpaCET_region == "Stroma"),
  n_sections = n_distinct(tumor_stroma_spots$sample_id),
  n_patients = n_distinct(tumor_stroma_spots$patient)
)
region_score_max <- max(region_plot_spots$GASPS_burden, na.rm = TRUE)
region_score_min <- min(region_plot_spots$GASPS_burden, na.rm = TRUE)
region_score_span <- max(region_score_max - region_score_min, 0.5)
region_annotation <- data.frame(
  bracket_y = region_score_max + 0.08 * region_score_span,
  label_y = region_score_max + 0.18 * region_score_span,
  label = ifelse(
    is.na(spot_region_p), "Spot-level Wilcoxon P = NA",
    sprintf("Spot-level Wilcoxon P = %.2g", spot_region_p)
  )
)

write_tsv(spot_region_stats, file.path(table_dir, "Figure2E_spot_region_statistics.tsv"))
write_tsv(spot_region_comparison, file.path(table_dir, "Figure2E_spot_wilcoxon.tsv"))

spatial_map <- function(data, value, title, palette = "continuous") {
  plot <- ggplot(data, aes(pixel_col, -pixel_row)) + coord_fixed() +
    labs(title = title, x = NULL, y = NULL) + paper_theme() +
    theme(axis.text = element_blank(), axis.ticks = element_blank(), panel.grid = element_blank())
  if (palette == "region") {
    plot + geom_point(aes(colour = .data[[value]]), size = 1.25) +
      scale_colour_manual(values = c("Stroma" = "#4DAF4A", "Interface" = "#FFB000", "Tumor" = "#E41A1C"), drop = FALSE)
  } else {
    plot + geom_point(aes(colour = .data[[value]]), size = 1.25) +
      scale_colour_viridis_c(option = ifelse(value == "GASPS_burden", "magma", "viridis"), end = 0.95)
  }
}

p_a <- spatial_map(representative_spots, "SpaCET_malignant", "A  SpaCET malignant fraction")
p_b <- spatial_map(representative_spots, "SpaCET_region", "B  Tumor–stroma interface", "region")
p_c <- spatial_map(representative_spots, "GASPS_burden", "C  GASPS genomic-event burden")
p_d <- ggplot(representative_spots, aes(SpaCET_malignant, GASPS_burden, colour = SpaCET_region)) +
  geom_point(size = 0.7, alpha = 0.55) +
  geom_ribbon(
    data = figure2d_curve,
    aes(SpaCET_malignant, ymin = ci_low, ymax = ci_high),
    inherit.aes = FALSE, fill = "#A6CEE3", alpha = 0.25
  ) +
  geom_line(
    data = figure2d_curve,
    aes(SpaCET_malignant, fitted_burden),
    inherit.aes = FALSE, colour = "#2C7FB8", linewidth = 0.85
  ) +
  scale_colour_manual(values = c("Stroma" = "#4DAF4A", "Interface" = "#FFB000", "Tumor" = "#E41A1C"), drop = FALSE) +
  labs(
    title = "D  Cross-method spot concordance",
    subtitle = sprintf(
      "%s; Spearman ρ = %.2f\n%s; 95%% pointwise CI",
      representative, representative_stat$spearman_rho, figure2d_curve_label
    ),
    x = "SpaCET malignant fraction", y = "GASPS burden", colour = "Region"
  ) + paper_theme()

p_e <- ggplot(region_plot_spots, aes(SpaCET_region, GASPS_burden, colour = SpaCET_region)) +
  geom_violin(aes(fill = SpaCET_region), alpha = 0.16, width = 0.82, linewidth = 0.3) +
  geom_boxplot(outlier.shape = NA, width = 0.24, linewidth = 0.4, fill = "white") +
  geom_jitter(width = 0.15, size = 0.5, alpha = 0.32) +
  geom_segment(
    data = region_annotation,
    aes(x = 1, xend = 3, y = bracket_y, yend = bracket_y),
    inherit.aes = FALSE, colour = "black", linewidth = 0.4
  ) +
  geom_text(
    data = region_annotation,
    aes(x = 2, y = label_y, label = label),
    inherit.aes = FALSE, colour = "black", size = 2.8
  ) +
  scale_colour_manual(values = c("Stroma" = "#4DAF4A", "Interface" = "#FFB000", "Tumor" = "#E41A1C"), guide = "none") +
  scale_fill_manual(values = c("Stroma" = "#4DAF4A", "Interface" = "#FFB000", "Tumor" = "#E41A1C"), guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.25))) +
  labs(
    title = "E  GASPS across spatial regions",
    subtitle = "Up to 1,000 spots per region, balanced across sections; Tumor vs Stroma test",
    x = NULL, y = "GASPS burden"
  ) +
  paper_theme()

p_f <- ggplot(patient_stats, aes(reorder(patient, spearman_rho), spearman_rho)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey60") +
  geom_segment(aes(xend = patient, y = 0, yend = spearman_rho), linewidth = 0.5, colour = "grey55") +
  geom_point(aes(size = n_sections), colour = "#7B3294") +
  coord_flip() +
  labs(
    title = "F  Concordance across patients",
    subtitle = if (is.null(rho_test)) "Descriptive" else sprintf("One-sample Wilcoxon P = %.2g", rho_test$p.value),
    x = NULL, y = "Median section Spearman ρ", size = "Sections"
  ) + paper_theme()

p_g <- ggplot(patient_stats, aes(stage_number, tumor_GASPS, label = patient)) +
  geom_point(size = 2.1, colour = "#D95F02") +
  geom_smooth(
    data = patient_stats, aes(stage_number, tumor_GASPS), inherit.aes = FALSE,
    method = "lm", formula = y ~ x, se = TRUE, colour = "grey25", linewidth = 0.6
  ) +
  geom_text(nudge_y = 0.04, size = 2.5, check_overlap = TRUE) +
  scale_x_continuous(breaks = 1:4, labels = paste0("T", 1:4)) +
  labs(
    title = "G  Exploratory pathologic T-category association",
    subtitle = paste0("Patient-level; n = ", nrow(patient_stats), "; not a survival analysis"),
    x = "Pathologic T category", y = "Median tumor-region GASPS burden"
  ) + paper_theme()

standalone_panels <- list(
  Figure2A_SpaCET_malignant_fraction = list(plot = p_a, width = 5.0, height = 4.8),
  Figure2B_tumor_stroma_interface = list(plot = p_b, width = 5.2, height = 4.8),
  Figure2C_spatial_GASPS_burden = list(plot = p_c, width = 5.0, height = 4.8),
  Figure2D_spot_concordance = list(plot = p_d, width = 6.5, height = 5.0),
  Figure2E_spatial_region_comparison = list(plot = p_e, width = 7.5, height = 5.0),
  Figure2F_patient_concordance = list(plot = p_f, width = 6.5, height = 5.0),
  Figure2G_pathologic_T_association = list(plot = p_g, width = 6.5, height = 5.0)
)
for (panel_name in names(standalone_panels)) {
  panel <- standalone_panels[[panel_name]]
  save_paper_figure(
    panel$plot, file.path(figure_dir, panel_name), panel$width, panel$height
  )
}

figure <- ((p_a | p_b | p_c) / (p_d | p_e) / (p_f | p_g)) +
  plot_layout(heights = c(1, 1, 1.05), guides = "collect") +
  plot_annotation(
    title = "Figure 2 | Spatial validation of GASPS with SpaCET in LUAD",
    subtitle = "Inference is summarized by section and patient; spot-level associations are descriptive"
  )
save_paper_figure(figure, file.path(figure_dir, "Figure2_spatial_GASPS_SpaCET_validation"), 13.2, 11.0)

writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo_spatial.txt"))
message("Spatial validation complete: ", figure_dir)
