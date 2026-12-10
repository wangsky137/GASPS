# Cell-type-specific and spatial GASPS

These workflows use cell-type-specific TF-IDF weights derived from an annotated
lung cancer single-cell atlas. For each gene, TF is its mean expression in
malignant epithelial cells. IDF downweights genes detected in more than 5% of
cells across many annotated cell types. The product is divided by its maximum
across genes and multiplies the regulator weights for each genomic event.

For each of eight genomic events, the workflow subtracts the down-regulated
signature NES from the up-regulated signature NES. It scales the resulting
event scores and computes a burden score as the root mean square of their
positive components. The single-cell analysis trains weights in two
patient-level folds and scores held-out patients. It also saves a weight vector
trained across the atlas for spatial scoring. The spatial analysis applies
that vector to Visium spots and compares the resulting GASPS burden with
SpaCET estimates of malignant fractions and tumor, interface, and stroma regions.

## Common inputs

- The original `BASE_sc.R` implementation that defines `base5_sc_cpp`, with
  its C++ backend and R dependencies available.
- The `TCGA-LUNG-GenomicEvent-Profile_4base_Gene.txt` regulator file used in
  the validation analyses, with gene symbols and paired up/down profiles.
- R packages Matrix, data.table, ggplot2, dplyr, tidyr, and patchwork.

Run the commands from the repository root. Set a dedicated output directory
for each set of inputs and scoring options, since the scripts reuse cached
data and scores.

```bash
export GASPS_ROOT="$PWD/validation_run"
export GASPS_BASE_SC=/path/to/BASE_sc.R
export GASPS_REGULATORS=/path/to/TCGA-LUNG-GenomicEvent-Profile_4base_Gene.txt
export GASPS_WORKERS=4
```

## Cell-type-specific single-cell analysis

The R script requires Seurat, schard, AnnotationDbi, org.Hs.eg.db, readr, and
cluster. Supply the annotated atlas H5AD with raw counts, UMAP coordinates,
and the metadata fields listed in the script.

```bash
export GASPS_SC_H5AD=/path/to/annotated_atlas.h5ad
Rscript validation/01_single_cell_gasps_validation.R
```

For large files, optionally subset the atlas first using Python with anndata,
NumPy, and pandas. Point `GASPS_SC_H5AD` at the resulting subset.

```bash
python3 validation/prepare_sc_subset.py \
  --input /path/to/annotated_atlas.h5ad \
  --output "$GASPS_ROOT/atlas_subset.h5ad" \
  --selection-out "$GASPS_ROOT/gasps_validation/source_data/atlas_subset_selection.tsv"
```

Atlas mutation labels describe the sample. Figure 1E comparisons against pooled
wild-type cells are descriptive because cells within a donor share the same
sample annotation.

## Calculate TF-IDF weights separately

To calculate weights without running the validation, save a gene-by-cell
raw-count matrix as an RDS file and provide a TSV with `cell` and
`cell_type_predicted` columns. Use unique gene symbols and matching cell IDs.
Supply the cells you want to train on in the counts matrix. The script aligns
annotations to those cells and saves a named numeric vector that spatial GASPS
can read directly.

```bash
Rscript validation/calculate_tfidf_weights.R counts.rds cell_types.tsv weights.rds
export GASPS_SPATIAL_WEIGHTS="$PWD/weights.rds"
```

The default target label is `Epithelial cell malignant`. To use another target
label or annotation column, pass the label as the fourth argument and the
column name as the fifth argument.

## Spatial analysis

The spatial script requires SpaCET and mgcv. Put paired
`*-filtered_feature_bc_matrix.h5` and `*-spatial.tar` files in one directory.
The sample names are used to join Visium sections to clinical metadata.
Obtain the spatial files and the clinical workbook from [BioStudies
E-MTAB-13530](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-13530)
and [De Zuani et al., Supplementary Data 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC11116453/).

Run this step after single-cell analysis, or set `GASPS_SPATIAL_WEIGHTS` to
an existing `single_cell_patient_tfidf_weights_for_spatial.rds` file.

```bash
export GASPS_SPATIAL_INPUT=/path/to/E-MTAB-13530
export GASPS_CLINICAL="$GASPS_ROOT/article_metadata/clinical_metadata.tsv"
python3 validation/extract_PMC11116453_clinical.py /path/to/supplement.xlsx "$GASPS_CLINICAL"
Rscript validation/02_spatial_gasps_spacet_validation.R
```

Both workflows write figures, source tables, caches, and session information
under `$GASPS_ROOT/gasps_validation/`.
