# Scale-dependent resolution of HPV16 E6 and E7 transcriptional programmes across *in vitro* models, bulk tumours, and single-cell cervical cancer

[![R](https://img.shields.io/badge/R-4.4.1-276DC3?logo=r&logoColor=white)](https://www.r-project.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24942959.svg)](https://doi.org/10.5281/zenodo.24942959)

Reproducible analysis code, signature registries, session logs, supplementary tables, and figure-assembly scripts accompanying:

> **Aref Movaqar, Atieh Yaghoubi.** *Scale-dependent resolution of HPV16 E6 and E7 transcriptional programmes across in vitro models, bulk tumours, and single-cell cervical cancer*

## Overview

This repository implements an end-to-end, seven-dataset multi-scale transcriptomic evaluation of HPV16 E6 and E7 across primary human keratinocytes, isogenic covalent pharmacological inhibition, immortalised keratinocytes, three bulk human tumour cohorts (*n* = 1,091), and longitudinal single-cell cervical cancer biopsies (69,585 QC-filtered cells):

| Layer | Dataset | System / Cohort | Primary Analytical Role |
| :--- | :--- | :--- | :--- |
| **1. Primary perturbation** | `GSE235662` | Primary human keratinocytes (4 paired healthy donor blocks: pLXSN, E6, E7, E6E7) | Donor-paired E6/E7 separation, canonical target verification, interaction precision (`C4`), and gene-set benchmarking |
| **2. Isogenic pharmacology** | `GSE308563` | SiHa WT, SiHa C51S (target-dead), RPE-1 + 5 µM KTI-240 vs. DMSO | Shared electrophile stress subtraction (`OnTarget = WT − C51S`) & Cys51-dependent E6 signature reversal |
| **3. Immortalised control** | `GSE228187` | HaCaT cells transduced with HPV16/HPV84 E5, E6, E7 vs. pLVX-puro | Empty-vector transduction confounding & correlation-aware testing (`camera`, `fry`) |
| **4. Bulk tumour detection** | `TCGA-HNSC` | Primary head & neck SCC (*n* = 497; 70 HPV+, 413 HPV−) | HPV discrimination (AUC/OR) vs. expression- and proliferation-matched random nulls; external survival negative control |
| **5. Bulk survival & viral load** | `TCGA-CESC` | Primary cervical cancer (*n* = 294; 68 OS, 68 PFS, 51 DSS events) | Viral-load tracking & proliferation-mediator collinearity, 10,000-draw Monte Carlo matched nulls, `singscore` weighting, 70-model global BH FDR, `e7_down` gene-identity blocks (`ECM_core`, `PCDH_cluster`, `other`) |
| **6. External clinical cohort** | `GSE44001` | Surgical FIGO IA2–IIA cervical cancer (*n* = 300, 38 DFS events, WG-DASL) | External non-replication, 30-gene cross-platform sensitivity, Wald heterogeneity |
| **7. Single-cell & pseudobulk** | `GSE297041` | Primary cervical cancer scRNA-seq (81,420 raw / 69,585 strict-QC cells, 18 biopsies, 10 patients) | 99.3% tumour-restricted viral UMIs, cell-intrinsic `E7_UP` viral tracking & within-cell `HPV16-E6/E7` co-detection (`CE326`, *n* = 5,206), quantitative signature portability / non-epithelial dominance index (74.7%–93.1% across keratinocyte signatures; 72.1% for `OnTarget_UP`), patient-paired pseudobulk lineage inversion (66 FDR-controlled paired *t* & exact Wilcoxon tests), and longitudinal chemoradiation turnover |

## Repository Structure

```text
hpv16-e6-e7-multiscale-transcriptomics/
├── README.md
├── LICENSE
├── .gitignore
├── R/
│   ├── 00_install.R                       # Package installation & environment setup
│   ├── 00_common.R                        # Shared helpers, paths & plotting themes
│   ├── 01_GSE235662_core.R                # Donor-paired DE, PCA, canonical markers & C1–C5 contrasts
│   ├── 02_GSE308563_mirror.R              # KTI-240 OnTarget/Selectivity contrasts & E6 reversal mirror
│   ├── 03_sensitivity_and_rotation.R      # limma::treat, camera (0.01 vs NA), fry & mroast benchmarks
│   ├── 03b_E6signature_igc_check.R        # Residual inter-gene correlation (VIF) & E6 signature sensitivity
│   ├── 03c_GSE228187_confound.R           # HaCaT empty-vector vs matched-E5 confounding benchmark
│   ├── 04_TCGA_validation.R               # TCGA-HNSC/CESC singscore projection & matched-null benchmarks
│   ├── 04b_CESC_E7_sensitivity.R          # TCGA-CESC survival, HPV/RT strata & immune adjustments
│   ├── 05_mechanism.R                     # Six a priori functional arms of E7
│   ├── 05b_e7down_dissection.R            # Three-block e7_down decomposition & CAF stroma adjustment
│   ├── 05c_GSE44001_validation.R          # External surgical cohort DFS evaluation & Wald heterogeneity
│   ├── 06_figures.R                       # Assembly of Manuscript Figures 1–4 and Figure 6 (SVG & PDF masters)
│   ├── 07_revision_analyses.R             # Global BH FDR (70 models), PH diagnostics & model registries
│   ├── 08_revision_sensitivity.R          # 10,000-draw Monte Carlo nulls, weighting, 30-gene & C4 MDE
│   ├── 09a_find_scRNA_datasets.r          # Systematic GEO query for cervical cancer scRNA-seq cohorts
│   ├── 09b_inspect_GSE297041.r            # Local Seurat RDS inspection & signature coverage check
│   ├── 09c_cluster_markers_and_hpv.r      # Canonical lineage marker & patient HPV genotype profiling
│   ├── 09d_scRNA_audit.R                  # Unfiltered single-cell, pseudobulk, viral & RT analysis
│   ├── 09e_scRNA_qc_and_fig6.R            # Strict mitochondrial QC sensitivity & Manuscript Figure 5 assembly
│   └── 09f_portability_and_viral_corr.R   # Within-cell CE326 E6–E7 correlation & 5-signature portability index
├── supplementary/
│   └── Supplementary_Tables_S1_to_S6.xlsx # Complete supplementary workbook (S1a–S1b, S2–S5, S6a–S6b)
├── results/
│   ├── 07_revision/                       # Master 70-model survival BH table & signature gene-list CSVs
│   ├── 08_revision_sensitivity/           # Sensitivity CSVs & summary log
│   ├── 09_scrna/                          # scRNA-seq QC, cellular-origin, pseudobulk, viral-corr (04), portability (05) & 09f sessionInfo (06)
│   └── session/                           # R sessionInfo() logs for reproducibility
└── figures/
    ├── figure_1.svg ... figure_6.svg                # Editable vector masters (Figures 1–4 & 6)
    ├── figure_1.pdf ... figure_6.pdf                # Publication-grade font-embedded vector PDFs
    └── Figure_1_600dpi.png ... Figure_6_600dpi.png  # 600 DPI submission rasters (opaque white)
