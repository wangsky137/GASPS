# GASPS
A statistical framework for integrating cancer genomic and transcriptomic data to enhance patient stratification.
## Overview
This repository accompanies the manuscript: **"GASPS: A Multi-Omics Framework for Defining Genomic Aberration-Driven Signatures and Predicting Patient Outcomes in Lung Cancer."**

GASPS (Genomic Aberration-Derived Signature for Patient Stratification) is a statistical framework that systematically models the transcriptome consequences of driver genomic aberrations, including somatic mutations, gene amplifications, and deletions. By linking these genomic events to gene expression changes, GASPS defines robust gene signatures that can be applied to independent tumor samples to compute patient-specific scores reflecting pathway-level deregulation.

We demonstrated that genomic aberration-derived signature scores provide stronger prognostic and predictive value than traditional genomic mutation status alone. Applying this framework to lung adenocarcinoma (LUAD) datasets, we defined 38 driver gene signatures and validated their ability to predict prognosis and therapy response across multiple independent datasets.

GASPS is a scalable and generalizable tool designed to support precision oncology through improved patient stratification and outcome prediction, and can be readily extended to other cancer types.

## Summary

* **Aberrations screening:** Cancer-related genomic aberrations were identified by focusing on driver genes curated in the COSMIC (Catalogue Of Somatic Mutations In Cancer) database. Only mutations and copy number alterations present in at least 10% of tumor samples were retained for downstream modeling. These genomic events are cancer type-specific and  can be defined by users based on their research interests."

* **Modeling:** Multivariate linear regression models were constructed to associate gene expression levels with the presence or absence of selected driver genomic aberrations, adjusting for relevant clinical covariates.

* **Signature Definition:** Informative genes were selected based on the significance (p-values) and regression coefficients from the multivariate models. Weighted gene signature profiles were then generated for each genomic aberration.

* **Signature Scoring:** A modified, rank-based BASE (Binding Association with Sorted Expression) algorithm was applied to sample-specific gene expression profiles to calculate aberration signature scores.

* **Clinical Prediction:** The derived signature scores can be used as predictive biomarkers to assess clinical outcomes, including patient survival and treatment response. 

## Database used

* TCGA-LUAD: RNA-seq, somatic mutations, CNVs, clinical data (FireBrowse).

## Project structure

```
├── data/                                  # Example of calculated signature scores
│   ├── TCGA_LUNG_GenomicEvent_Profile.txt # weighted file
│   ├── TCGA_LUAD_GenomicSig_Score.txt     # calculated scores  
├── src/                                   # Main analysis scripts
│   ├── model_gene_expression.r            # modeling
│   ├── caculate_scores.r                  # bulk score calculation (single-thread)
│   ├── calculate_scores_multi.R           # bulk score calculation (multi-thread)
│   ├── caculate_scores_sc.R               # single-cell score calculation (Rcpp + multi-thread)
│   ├── base5_cpp.cpp                      # C++ backend for single-cell scoring
│   ├── calculate_tfidf_weights.R            # Cell-type-specific gene weights
├── README.md
```

## Scoring options

* **Bulk RNA-seq (single-thread):** `src/caculate_scores.r`
* **Bulk RNA-seq (multi-thread):** `src/calculate_scores_multi.R` (uses `foreach` + `doParallel`)
* **Single-cell RNA-seq (multi-thread):** `src/caculate_scores_sc.R` (uses `Rcpp` backend in `src/base5_cpp.cpp`)

## Cell-type-specific TF-IDF weighting for single-cell GASPS

A bulk-derived GASPS signature can include genes detected across many cell
types. In single-cell data, TF-IDF weighting emphasizes genes with high mean
expression in the target cell type and downweights genes detected broadly
across annotated cell types. The weight multiplies each gene's existing
regulator weight in both the up and down profiles of every genomic event.

For gene $g$, let $K$ be the number of annotated cell types and $D_g$ the
number of those types in which the gene has a nonzero count in more than 5% of
cells. Let $T$ be the set of target cells, $n_T$ its size, and $x_{g,c}$ the raw
count for gene $g$ in cell $c$. The weights are calculated as follows.

$$
\mathrm{TF}_g = \frac{1}{n_T}\sum_{c \in T} x_{g,c},
\qquad
\mathrm{IDF}_g = \log\!\left(\frac{K+1}{D_g+1}\right),
\qquad
w_g = \frac{\mathrm{TF}_g\mathrm{IDF}_g}{\max_h(\mathrm{TF}_h\mathrm{IDF}_h)}.
$$

### Calculate weights

Save an annotated training set's raw counts as a gene-by-cell R matrix or
sparse matrix with unique gene symbols and cell IDs. Supply a TSV with
`cell` and `cell_type_predicted` columns. Include the target and other cell
types so the script can measure how broadly each gene is detected. When
evaluating performance on held-out patients, calculate the weights using
training patients only.

```bash
Rscript src/calculate_tfidf_weights.R training_counts.rds cell_types.tsv weights.rds
```

The default target is `Epithelial cell malignant`. To customize it, pass a
target label and annotation column as the fourth and fifth arguments.

### Apply weights and score cells

Run this example from the repository root with `Matrix`, `future.apply`,
`Rcpp`, and a C++ toolchain available. The scoring counts must use the same
gene identifiers as the training matrix and the GASPS regulator profiles.

```r
library(Matrix)
source("src/caculate_scores_sc.R")

counts <- readRDS("scoring_counts.rds")
weights <- readRDS("weights.rds")
regulators <- as.matrix(read.delim(
  "data/TCGA_LUNG_GenomicEvent_Profile.txt", row.names = 1, check.names = FALSE
))

genes <- Reduce(intersect, list(rownames(counts), rownames(regulators), names(weights)))
weighted <- sweep(regulators[genes, , drop = FALSE], 1L, weights[genes], "*")
weighted <- weighted[rowSums(weighted != 0) > 0, , drop = FALSE]
stopifnot(nrow(weighted) > 0L)

result <- base5_sc_cpp(
  data = counts[rownames(weighted), , drop = FALSE],
  reg = weighted, perm = 100, workers = 1
)

up <- grep("\\.up_NES$", colnames(result$nes), value = TRUE)
down <- sub("\\.up_NES$", ".dn_NES", up)
stopifnot(length(up) > 0L, all(down %in% colnames(result$nes)))
event_scores <- result$nes[, up, drop = FALSE] - result$nes[, down, drop = FALSE]
colnames(event_scores) <- sub("\\.up_NES$", "", up)
```

Each column in `event_scores` contains the up-profile NES minus the
corresponding down-profile NES for one genomic event.

## Spatial GASPS

Use a raw gene-by-spot count matrix with gene symbols as rows and spot
barcodes as columns. Choose a scoring mode based on the biological question.

- **Overall spot scoring** uses the original GASPS regulator profiles to
  summarize genomic-event expression programs across the mixture of cells in
  each spot.
- **Tumor-focused spot scoring** multiplies the regulator profiles by TF-IDF
  weights learned from malignant epithelial cells in an annotated single-cell
  reference. This emphasizes genes expressed in malignant cells and detected
  in fewer annotated cell types. The scores still reflect the mixed expression
  measured in each spot. Use independent tumor annotations or cell-type
  fractions when interpreting the spatial patterns.

Run the example from the repository root. For the tumor-focused mode, generate
`weights.rds` as shown in the single-cell section and uncomment the line that
loads it.

```r
library(Matrix)
source("src/caculate_scores_sc.R")

spots <- readRDS("spatial_counts.rds")
regulators <- as.matrix(read.delim(
  "data/TCGA_LUNG_GenomicEvent_Profile.txt", row.names = 1, check.names = FALSE
))

weights <- NULL                    # Overall spot scoring
# weights <- readRDS("weights.rds") # Tumor-focused spot scoring

genes <- intersect(rownames(spots), rownames(regulators))
if (!is.null(weights)) {
  genes <- intersect(genes, names(weights))
  regulators <- sweep(regulators[genes, , drop = FALSE], 1L, weights[genes], "*")
  genes <- rownames(regulators)[rowSums(regulators != 0) > 0]
}
stopifnot(length(genes) > 0L)

set.seed(1)
result <- base5_sc_cpp(
  data = spots[genes, , drop = FALSE],
  reg = regulators[genes, , drop = FALSE], perm = 100, workers = 1
)
up <- grep("\\.up_NES$", colnames(result$nes), value = TRUE)
down <- sub("\\.up_NES$", ".dn_NES", up)
stopifnot(length(up) > 0L, all(down %in% colnames(result$nes)))
spot_scores <- result$nes[, up, drop = FALSE] - result$nes[, down, drop = FALSE]
colnames(spot_scores) <- sub("\\.up_NES$", "", up)
```

Join the rows of `spot_scores` to spatial coordinates by spot barcode and map
the event of interest across the tissue section. When inspecting both modes,
label the maps by scoring mode because weighting changes the signature and its
permutation-based normalization.

## Citation
If you use this work, please cite:
> Zijian Zhang, Xiang Wang, Chenyang Li, Robert Taylor Ripley, Jia Wu, Jianjun Zhang, Christopher I Amos, Chao Cheng. GASPS: A Multi-Omics Framework for Defining Genomic Aberration-Driven Signatures and Predicting Patient Outcomes in Lung Cancer (In submission)

## Contact
For questions and collaboration inquiries, please contact:
Zijian Zhang, Email: zijian.zhang@bcm.edu
Xiang Wang, Email: xiang.wang@bcm.edu
