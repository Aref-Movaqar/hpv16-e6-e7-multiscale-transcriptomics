## ============================================================================
## R/09f_portability_and_viral_corr.R
## 1. Within-cell HPV16-E6 vs HPV16-E7 transcript co-detection and partial
##    Spearman correlation in pre-RT Epithelial/Tumour cells of CE326 (n = 5,206)
## 2. Quantitative Signature Portability / Non-Epithelial Dominance Index
##    across all primary signatures, e7_down sub-blocks (ECM_core, PCDH_cluster,
##    other), and the 21-gene CAF/stromal reference panel in pre-RT GSE297041
##    (n = 41,832 strict-QC cells; 9 compartments)
##
## Uses only already-installed packages: Matrix, Seurat, readxl.
## Writes all outputs to results/09_scrna/:
##   - 04_viral_E6_E7_within_cell_corr.csv
##   - 05_signature_portability_index.csv
##   - 06_09f_sessionInfo.txt
## ============================================================================

set.seed(42)

# Portable working directory detection (works locally or from cloned GitHub repo)
if (!dir.exists("data/scRNA") && dir.exists("D:/medical virology/HPV-transcriptomics/hpv-reanalysis")) {
  setwd("D:/medical virology/HPV-transcriptomics/hpv-reanalysis")
}
PROJ   <- getwd()
SC_DIR <- file.path(PROJ, "data", "scRNA")
OUT    <- file.path(PROJ, "results", "09_scrna")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages({
  library(Matrix)
  library(Seurat)
  library(readxl)
})

## ----------------------------------------------------------------------------
## 1. Load GSE297041 RDS & apply exact 09e compartment mapping and strict QC
## ----------------------------------------------------------------------------
rds_path <- file.path(SC_DIR, "GSE297041_CESC_18_scRNA_rmdoublet_0.2_cluster_ident_without_anchor.rds")
if (!file.exists(rds_path)) {
  stop("GSE297041 RDS file not found at: ", rds_path)
}

cat("Loading GSE297041 RDS...\n")
obj <- readRDS(rds_path)
obj <- tryCatch(UpdateSeuratObject(obj), error = function(e) obj)

get_mat <- function(se, assay, layer_name) {
  tryCatch(
    GetAssayData(se, assay = assay, layer = layer_name),
    error = function(e) GetAssayData(se, assay = assay, slot = layer_name)
  )
}

rna_counts <- get_mat(obj, "RNA", "counts")
md         <- obj@meta.data
rm(obj); gc()

cl_vec <- as.integer(as.character(md$seurat_clusters))
comp_map <- c(
  "0"  = "T_NK",                 "1"  = "Myeloid",
  "2"  = "T_NK",                 "3"  = "Myeloid",
  "4"  = "Epithelial_Tumour",    "5"  = "Myeloid",
  "6"  = "Epithelial_Tumour",    "7"  = "Epithelial_Tumour",
  "8"  = "Epithelial_Tumour",    "9"  = "Epithelial_Tumour",
  "10" = "Myeloid",              "11" = "Epithelial_Glandular",
  "12" = "Fibroblast_CAF",       "13" = "T_NK",
  "14" = "Epithelial_Tumour",    "15" = "Endothelial",
  "16" = "B_Plasma",             "17" = "Pericyte_SMC",
  "18" = "Epithelial_Tumour",    "19" = "Epithelial_Tumour",
  "20" = "Epithelial_Tumour",    "21" = "Epithelial_Tumour",
  "22" = "B_Plasma",             "23" = "T_NK",
  "24" = "Mast"
)
comp_levels <- c(
  "Epithelial_Tumour", "Epithelial_Glandular", "Fibroblast_CAF",
  "Pericyte_SMC", "Endothelial", "Myeloid", "T_NK", "B_Plasma", "Mast"
)
md$compartment <- factor(unname(comp_map[as.character(cl_vec)]), levels = comp_levels)

# Strict QC identical to 09e: percent.mito <= 0.20 & excluding dying cluster 14
qc_strict <- (md$percent.mito <= 0.20 & cl_vec != 14L)
cat(sprintf(
  "Calibration check -> Strict QC cells: %d (expected 69585) | preRT strict: %d (expected 41832)\n",
  sum(qc_strict), sum(md$category == "preRT" & qc_strict)
))

# Auto-detect patient/sample metadata column containing "CE326"
pat_candidates <- names(which(sapply(md, function(col) any(grepl("CE326", as.character(col), fixed = TRUE)))))
if (length(pat_candidates) == 0) stop("Could not locate metadata column containing CE326.")
pat_col <- pat_candidates[1]
cat("Detected patient/sample metadata column:", pat_col, "\n")

# Restrict to strict-QC pre-RT cells
keep_pre   <- which(qc_strict & md$category == "preRT")
counts_pre <- rna_counts[, keep_pre, drop = FALSE]
md_pre     <- md[keep_pre, , drop = FALSE]
rm(rna_counts, md); gc()

nfeat_pre <- if ("nFeature_RNA" %in% colnames(md_pre)) md_pre$nFeature_RNA else Matrix::colSums(counts_pre > 0)
lib_pre   <- Matrix::colSums(counts_pre)

## ----------------------------------------------------------------------------
## 2. CHECK A: Within-cell HPV16-E6 vs HPV16-E7 correlation (CE326 pre-RT)
## ----------------------------------------------------------------------------
partial_spearman_fisher <- function(x, y, z) {
  rx <- rank(x, ties.method = "average")
  ry <- rank(y, ties.method = "average")
  rz <- rank(z, ties.method = "average")
  r_val <- cor(resid(lm(rx ~ rz)), resid(lm(ry ~ rz)))
  n <- length(x)
  se_z <- 1 / sqrt(n - 3 - 1) # k = 1 covariate (nFeature_RNA)
  z_stat <- atanh(pmin(pmax(r_val, -0.999999), 0.999999)) / se_z
  p_val <- 2 * pnorm(-abs(z_stat))
  list(rho = r_val, p = p_val, z = z_stat)
}

run_viral_pair <- function(pid, pat_e6, pat_e7, label) {
  idx <- which(
    grepl(pid, as.character(md_pre[[pat_col]]), fixed = TRUE) &
      md_pre$compartment == "Epithelial_Tumour"
  )
  e6_feats <- grep(pat_e6, rownames(counts_pre), value = TRUE, ignore.case = TRUE)
  e7_feats <- grep(pat_e7, rownames(counts_pre), value = TRUE, ignore.case = TRUE)
  cat(sprintf(
    "\n[%s] n_cells = %d | E6 feats: %s | E7 feats: %s\n",
    label, length(idx), paste(e6_feats, collapse = ","), paste(e7_feats, collapse = ",")
  ))
  if (length(idx) < 10 || length(e6_feats) == 0 || length(e7_feats) == 0) {
    stop("Insufficient cells or missing viral features for ", label)
  }

  e6_umi <- if (length(e6_feats) == 1) {
    as.numeric(counts_pre[e6_feats, idx])
  } else {
    as.numeric(Matrix::colSums(counts_pre[e6_feats, idx, drop = FALSE]))
  }
  e7_umi <- if (length(e7_feats) == 1) {
    as.numeric(counts_pre[e7_feats, idx])
  } else {
    as.numeric(Matrix::colSums(counts_pre[e7_feats, idx, drop = FALSE]))
  }

  e6_log <- log1p(e6_umi / lib_pre[idx] * 1e4)
  e7_log <- log1p(e7_umi / lib_pre[idx] * 1e4)
  nf     <- nfeat_pre[idx]

  raw_umi  <- suppressWarnings(cor.test(e6_umi, e7_umi, method = "spearman"))
  raw_log  <- suppressWarnings(cor.test(e6_log, e7_log, method = "spearman"))
  part_umi <- partial_spearman_fisher(e6_umi, e7_umi, nf)
  part_log <- partial_spearman_fisher(e6_log, e7_log, nf)

  both_pos <- sum(e6_umi > 0 & e7_umi > 0)
  dbl      <- (e6_umi > 0 & e7_umi > 0)
  part_dbl <- partial_spearman_fisher(e6_log[dbl], e7_log[dbl], nf[dbl])

  data.frame(
    Cohort                = label,
    n_cells               = length(idx),
    E6_pos                = sum(e6_umi > 0),
    E7_pos                = sum(e7_umi > 0),
    Both_pos              = both_pos,
    E7_only               = sum(e6_umi == 0 & e7_umi > 0),
    E6_only               = sum(e6_umi > 0 & e7_umi == 0),
    Neither               = sum(e6_umi == 0 & e7_umi == 0),
    Pct_E6_in_E7pos       = round(100 * both_pos / max(1, sum(e7_umi > 0)), 1),
    Pct_E7_in_E6pos       = round(100 * both_pos / max(1, sum(e6_umi > 0)), 1),
    Raw_Spearman_UMI      = round(unname(raw_umi$estimate), 4),
    Raw_Spearman_logCP10K = round(unname(raw_log$estimate), 4),
    Partial_rho_UMI       = round(part_umi$rho, 4),
    Partial_p_UMI         = signif(part_umi$p, 3),
    Partial_rho_logCP10K  = round(part_log$rho, 4),
    Partial_p_logCP10K    = signif(part_log$p, 3),
    Partial_rho_DoublePos = round(part_dbl$rho, 4),
    Partial_p_DoublePos   = signif(part_dbl$p, 3),
    stringsAsFactors      = FALSE
  )
}

viral_summary <- run_viral_pair("CE326", "HPV16.*E6$", "HPV16.*E7$", "CE326_preRT_HPV16")

cat("\n=== TABLE A: WITHIN-CELL VIRAL E6 vs E7 CORRELATION ===\n")
print(viral_summary, row.names = FALSE, width = 220)

## ----------------------------------------------------------------------------
## 3. CHECK B: Quantitative Signature Portability / Non-Epithelial Dominance
## ----------------------------------------------------------------------------
norm_pre <- counts_pre %*% Diagonal(x = 1e4 / lib_pre)
norm_pre@x <- log1p(norm_pre@x)

epi_comps    <- c("Epithelial_Tumour", "Epithelial_Glandular")
stroma_comps <- c("Fibroblast_CAF", "Pericyte_SMC", "Endothelial")
immune_comps <- c("Myeloid", "T_NK", "B_Plasma", "Mast")

comp_means <- sapply(comp_levels, function(cmp) {
  idx <- which(md_pre$compartment == cmp)
  Matrix::rowMeans(norm_pre[, idx, drop = FALSE])
})
rownames(comp_means) <- rownames(norm_pre)

# Locate Supplementary_Tables_S1_to_S6.xlsx cleanly across local or repo layouts
excel_candidates <- c(
  file.path(PROJ, "Supplementary_Tables_S1_to_S6.xlsx"),
  file.path(PROJ, "Supplementary", "Supplementary_Tables_S1_to_S6.xlsx"),
  file.path(PROJ, "Github Upload", "Supplementary", "Supplementary_Tables_S1_to_S6.xlsx")
)
excel_path <- excel_candidates[file.exists(excel_candidates)][1]
if (is.na(excel_path)) {
  stop("Supplementary_Tables_S1_to_S6.xlsx not found in expected paths.")
}
cat("\nReading signature gene lists from:", excel_path, "\n")

s1b <- as.data.frame(read_excel(excel_path, sheet = "Table_S1b_Gene_Lists", skip = 1))
req_cols <- c("Signature", "Direction", "HGNC Gene Symbol")
if (!all(req_cols %in% colnames(s1b))) {
  stop("Expected columns missing in Table_S1b_Gene_Lists: ", paste(req_cols, collapse = ", "))
}

# Print exact gene-count reconciliation against GSE297041 (verifies Table S1a)
cat("\n=== EXACT GENE COUNTS IN GSE297041 (Table S1a reconciliation) ===\n")
for (sig in unique(s1b$Signature)) {
  for (dir_val in unique(s1b$Direction[s1b$Signature == sig])) {
    g <- unique(na.omit(as.character(s1b$`HGNC Gene Symbol`[s1b$Signature == sig & s1b$Direction == dir_val])))
    in_mat   <- intersect(g, rownames(comp_means))
    expr_pre <- sum(rowSums(comp_means[in_mat, , drop = FALSE]) > 0)
    cat(sprintf(
      "  %-22s | %-5s | def=%3d | in_GSE297041=%3d | expr_preRT=%3d\n",
      sig, dir_val, length(g), length(in_mat), expr_pre
    ))
  }
}

# Exact column-based signature extraction (no regex ambiguity)
get_exact <- function(sig, dir_val) {
  unique(na.omit(as.character(s1b$`HGNC Gene Symbol`[s1b$Signature == sig & s1b$Direction == dir_val])))
}

sig_list <- list(
  E6_UP                = get_exact("E6_eBayes", "up"),
  E6_DOWN              = get_exact("E6_eBayes", "down"),
  E7_UP                = get_exact("E7_eBayes", "up"),
  e7_down              = get_exact("E7_eBayes", "down"),
  e7_down_ECM_core     = get_exact("e7_down_ECM_core", "down"),
  e7_down_PCDH_cluster = get_exact("e7_down_PCDH_cluster", "down"),
  e7_down_other        = get_exact("e7_down_other", "down"),
  OnTarget_UP          = get_exact("OnTarget_eBayes", "up"),
  OnTarget_DOWN        = get_exact("OnTarget_eBayes", "down"),
  CAF_stroma_panel     = get_exact("CAF_stroma_panel", "up")
)

calc_portability <- function(genes, sig_name) {
  g_pres <- intersect(genes, rownames(comp_means))
  if (length(g_pres) == 0) return(NULL)
  mat <- comp_means[g_pres, , drop = FALSE]
  tot <- rowSums(mat)
  keep_expr <- tot > 0
  mat <- mat[keep_expr, , drop = FALSE]
  tot <- tot[keep_expr]

  epi_s    <- rowSums(mat[, epi_comps, drop = FALSE]) / tot
  stroma_s <- rowSums(mat[, stroma_comps, drop = FALSE]) / tot
  immune_s <- rowSums(mat[, immune_comps, drop = FALSE]) / tot
  nonepi_s <- 1 - epi_s

  top_comp <- colnames(mat)[max.col(mat, ties.method = "first")]
  max_mean <- apply(mat, 1, max)
  subst    <- max_mean >= 0.01
  n_sub    <- sum(subst)

  data.frame(
    Signature             = sig_name,
    n_defined             = length(genes),
    n_expressed           = nrow(mat),
    n_subst_ge0.01        = n_sub,
    Pct_NonEpiDom_all     = round(100 * mean(nonepi_s > 0.5), 1),
    Pct_NonEpiDom_subst   = if (n_sub > 0) round(100 * mean(nonepi_s[subst] > 0.5), 1) else NA,
    Pct_NonTumPeak_subst  = if (n_sub > 0) round(100 * mean(top_comp[subst] != "Epithelial_Tumour"), 1) else NA,
    Mean_NonEpi_subst_pct = if (n_sub > 0) round(100 * mean(nonepi_s[subst]), 1) else NA,
    Median_Epi_pct        = round(100 * median(epi_s), 1),
    Median_Stroma_pct     = round(100 * median(stroma_s), 1),
    Median_Immune_pct     = round(100 * median(immune_s), 1),
    Median_NonEpi_pct     = round(100 * median(nonepi_s), 1),
    ExprW_NonEpi_pct      = round(100 * sum(tot * nonepi_s) / sum(tot), 1),
    ExprW_Stroma_pct      = round(100 * sum(tot * stroma_s) / sum(tot), 1),
    ExprW_Immune_pct      = round(100 * sum(tot * immune_s) / sum(tot), 1),
    ExprW_Epi_pct         = round(100 * sum(tot * epi_s) / sum(tot), 1),
    stringsAsFactors      = FALSE
  )
}

port_summary <- do.call(rbind, lapply(names(sig_list), function(nm) calc_portability(sig_list[[nm]], nm)))

cat("\n=== TABLE B: SIGNATURE PORTABILITY / NON-EPITHELIAL DOMINANCE INDEX ===\n")
print(port_summary, row.names = FALSE, width = 220)

## ----------------------------------------------------------------------------
## 4. Save outputs & log complete sessionInfo()
## ----------------------------------------------------------------------------
out_viral <- file.path(OUT, "04_viral_E6_E7_within_cell_corr.csv")
out_port  <- file.path(OUT, "05_signature_portability_index.csv")
out_sess  <- file.path(OUT, "06_09f_sessionInfo.txt")

write.csv(viral_summary, out_viral, row.names = FALSE)
write.csv(port_summary,  out_port,  row.names = FALSE)

sink(out_sess)
cat("=== R/09f_portability_and_viral_corr.R sessionInfo() ===\n")
cat("Timestamp:", as.character(Sys.time()), "\n\n")
print(sessionInfo())
sink()

cat("\nDONE! Saved outputs to:\n")
cat("  -", out_viral, "\n")
cat("  -", out_port,  "\n")
cat("  -", out_sess,  "\n")
