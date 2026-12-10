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
├── validation/                            # Cell-type-specific and spatial GASPS
├── README.md
```

## Scoring options

* **Bulk RNA-seq (single-thread):** `src/caculate_scores.r`
* **Bulk RNA-seq (multi-thread):** `src/calculate_scores_multi.R` (uses `foreach` + `doParallel`)
* **Single-cell RNA-seq (multi-thread):** `src/caculate_scores_sc.R` (uses `Rcpp` backend in `src/base5_cpp.cpp`)

See the [cell-type-specific and spatial workflows](validation/README.md) for the TF-IDF weighting method, input files, and SpaCET comparison.

## Citation
If you use this work, please cite:
> Zijian Zhang, Xiang Wang, Chenyang Li, Robert Taylor Ripley, Jia Wu, Jianjun Zhang, Christopher I Amos, Chao Cheng. GASPS: A Multi-Omics Framework for Defining Genomic Aberration-Driven Signatures and Predicting Patient Outcomes in Lung Cancer (In submission)

## Contact
For questions and collaboration inquiries, please contact:
Zijian Zhang, Email: zijian.zhang@bcm.edu
Xiang Wang, Email: xiang.wang@bcm.edu
