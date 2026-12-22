#!/usr/bin/env Rscript
################################################################################
# TARGET HERV / LINE-1 locus-level analysis of the full cohort (no subsampling).
#
# Usage: Rscript 01_pipeline.R <HERV|LINE> [output folder] [stranded only: 0|1]
#   Rscript 01_pipeline.R HERV                             # full cohort, 3,155 samples
#   Rscript 01_pipeline.R HERV TARGET_Analysis_stranded 1  # stranded libraries only, 2,847 samples
# The project folder is the working directory, or the environment variable TARGET_TE_BASE.
#
# Workflow:
#   raw Telescope counts + TPM from the full matrix
#     -> log2(TPM+1) > 1 and >= 5 reads in >= 10 samples
#     -> TMM logCPM (edgeR)
#     -> outlier-dominance < 10 and variance above the 25th percentile
#     -> UMAP (uwot, correlation, n_neighbors 25, min_dist 0.5, seed 1234)
#     -> Kruskal-Wallis across cancer types (BH) + Cohen's d, top type vs rest
# Grouping variable: cancer type (GDC project; ALL-P1/P2/P3 merged into ALL).
################################################################################

args <- commandArgs(trailingOnly = TRUE)
CLASS <- if (length(args) >= 1) toupper(args[1]) else "HERV"
stopifnot(CLASS %in% c("HERV", "LINE"))
# Optional: output folder name and stranded-only flag (0/1).
OUT_ROOT      <- if (length(args) >= 2) args[2] else "TARGET_Analysis"
STRANDED_ONLY <- length(args) >= 3 && args[3] == "1"

BASE <- Sys.getenv("TARGET_TE_BASE", unset = getwd())   # project folder holding merged/, meta-data/ and annotation/
COUNTS_FILE <- file.path(BASE, "merged", paste0("TARGET_", tolower(CLASS), "_counts.tsv.gz"))
LOCI_FILE   <- file.path(BASE, "merged", paste0("TARGET_", tolower(CLASS), "_loci.tsv"))
META_FILE   <- file.path(BASE, "merged", "TARGET_sample_metadata_extended.tsv")
SHEET_FILE  <- file.path(BASE, "meta-data", "gdc_sample_sheet.2026-09-28.tsv")

MIN_LOG2TPM_DETECTION  <- 1
MIN_TPM_PREVALENCE_N   <- 10
MIN_RAW_COUNT_SUPPORT  <- 5
MIN_COUNT_PREVALENCE_N <- 10
MAX_OUTLIER_DOMINANCE  <- 10
VARIANCE_QUANTILE_CUT  <- 0.25
MIN_GROUP_N            <- 10     # so that CCSK (n = 13) is tested
KRUSKAL_BH_CUTOFF      <- 0.05
MIN_COHENS_D           <- 0.8
KNN_K                  <- 15

OUTDIR    <- file.path(BASE, OUT_ROOT, CLASS, "Output")
TABLE_DIR <- file.path(OUTDIR, "tables")
FIG_DIR   <- file.path(OUTDIR, "figures")
dir.create(TABLE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages({
  library(data.table); library(matrixStats); library(edgeR); library(uwot)
})
set.seed(1234)
wtsv <- function(x, f) fwrite(x, file.path(TABLE_DIR, f), sep = "\t", quote = FALSE)

############################
# 1. Samples and cancer type
############################
meta  <- fread(META_FILE, sep = "\t", data.table = FALSE)
sheet <- fread(SHEET_FILE, sep = "\t", data.table = FALSE)
meta$project_sheet <- sheet[["Project ID"]][match(meta$file_id, sheet[["File ID"]])]
stopifnot(!anyNA(meta$project_sheet), all(meta$project_sheet == meta$project))

type_map <- c("TARGET-AML" = "AML", "TARGET-ALL-P1" = "ALL", "TARGET-ALL-P2" = "ALL",
              "TARGET-ALL-P3" = "ALL", "TARGET-NBL" = "NBL", "TARGET-WT" = "WT",
              "TARGET-OS" = "OS", "TARGET-RT" = "RT", "TARGET-CCSK" = "CCSK")
meta$cancer_type  <- unname(type_map[meta$project_sheet])
meta$organ_system <- ifelse(meta$cancer_type %in% c("AML", "ALL"), "Hematologic", "Solid")

# One BAM per specimen, QC pass, tumor at diagnosis.
keep <- meta$selected_for_analysis == "yes" & meta$qc_pass == "yes" &
  meta$tissue_type == "Tumor" & meta$sample_group == "diagnosis"
if (STRANDED_ONLY) keep <- keep & meta$telescope_mode == "RF"
meta2 <- meta[keep, , drop = FALSE]
message("Samples kept: ", nrow(meta2), " of ", nrow(meta))

type_counts <- as.data.frame(table(cancer_type = meta2$cancer_type), responseName = "n_samples",
                             stringsAsFactors = FALSE)
type_counts$organ_system <- ifelse(type_counts$cancer_type %in% c("AML", "ALL"), "Hematologic", "Solid")
type_counts <- type_counts[order(-type_counts$n_samples), ]
valid_types <- type_counts$cancer_type[type_counts$n_samples >= MIN_GROUP_N]
wtsv(type_counts, "02_cancer_type_counts.tsv")

############################
# 2. Counts and TPM
############################
cnt <- fread(cmd = paste("zcat", shQuote(COUNTS_FILE)), sep = "\t", data.table = FALSE)
loci_ids <- cnt[[1]]
cnt <- as.matrix(cnt[, -1, drop = FALSE]); rownames(cnt) <- loci_ids
stopifnot(all(meta2$file_id %in% colnames(cnt)))
cnt <- cnt[, meta2$file_id, drop = FALSE]                 # loci x samples
n_loci_matrix <- nrow(cnt)

loci <- fread(LOCI_FILE, sep = "\t", data.table = FALSE)
loci$length_bp <- loci$end - loci$start + 1
stopifnot(all(rownames(cnt) %in% loci$locus))
len_kb <- loci$length_bp[match(rownames(cnt), loci$locus)] / 1000

# TPM from the full, unfiltered matrix of this class.
rpk <- cnt / len_kb
tpm <- t(t(rpk) / (colSums(rpk) / 1e6))
tpm[!is.finite(tpm)] <- 0

counts_raw <- t(cnt); tpm_raw <- t(tpm)                   # samples x loci
rm(cnt, tpm, rpk); invisible(gc())
n_loci_quantified <- sum(colSums(counts_raw) > 0)
wtsv(meta2, "01_samples_used.tsv")

############################
# 3. Biological filtering (TPM + raw-count support)
############################
log2tpm <- log2(tpm_raw + 1)
tpm_prevalence_n <- colSums(log2tpm > MIN_LOG2TPM_DETECTION)
count_support_n  <- colSums(counts_raw >= MIN_RAW_COUNT_SUPPORT)
biofilter_tbl <- data.frame(
  locus = colnames(counts_raw),
  mean_log2tpm = colMeans(log2tpm), max_log2tpm = colMaxs(log2tpm),
  tpm_prevalence_n = tpm_prevalence_n, count_support_n = count_support_n,
  pass_tpm_prevalence = tpm_prevalence_n >= MIN_TPM_PREVALENCE_N,
  pass_count_support = count_support_n >= MIN_COUNT_PREVALENCE_N)
biofilter_tbl$pass_biological_filter <- biofilter_tbl$pass_tpm_prevalence & biofilter_tbl$pass_count_support
wtsv(biofilter_tbl, "03_biological_filtering_loci.tsv")
biofilter_loci <- biofilter_tbl$locus[biofilter_tbl$pass_biological_filter]
message("Expressed loci: ", length(biofilter_loci), " / ", ncol(counts_raw))

############################
# 4. TMM normalisation
############################
dge <- DGEList(counts = t(counts_raw[, biofilter_loci, drop = FALSE]))
dge <- calcNormFactors(dge, method = "TMM")
expr_tmm <- t(cpm(dge, log = TRUE, prior.count = 1))      # samples x loci
expr_tmm <- expr_tmm[, colVars(expr_tmm) > 0, drop = FALSE]
stopifnot(all(rownames(expr_tmm) == meta2$file_id))

############################
# 5. High-confidence filtering
############################
median_expr <- colMedians(expr_tmm); mad_expr <- colMads(expr_tmm)
max_expr <- colMaxs(expr_tmm); var_expr <- colVars(expr_tmm)
outlier_dominance <- (max_expr - median_expr) / (mad_expr + 1e-6)
var_cut <- as.numeric(quantile(var_expr, VARIANCE_QUANTILE_CUT))
highconf_tbl <- data.frame(
  locus = colnames(expr_tmm), mean_logCPM_TMM = colMeans(expr_tmm),
  median_logCPM_TMM = median_expr, max_logCPM_TMM = max_expr, mad_logCPM_TMM = mad_expr,
  variance_logCPM_TMM = var_expr, outlier_dominance = outlier_dominance,
  pass_outlier = outlier_dominance < MAX_OUTLIER_DOMINANCE, pass_variance = var_expr > var_cut)
highconf_tbl$high_confidence <- highconf_tbl$pass_outlier & highconf_tbl$pass_variance
wtsv(highconf_tbl, "04_high_confidence_loci.tsv")
highconf_loci <- highconf_tbl$locus[highconf_tbl$high_confidence]
expr_highconf <- expr_tmm[, highconf_loci, drop = FALSE]
message("High-confidence loci: ", length(highconf_loci), " / ", ncol(expr_tmm))
fwrite(data.frame(Sample = rownames(expr_highconf), expr_highconf, check.names = FALSE),
       file.path(TABLE_DIR, "08_TMM_logCPM_high_confidence_matrix.tsv.gz"), sep = "\t")

############################
# 6. UMAP and neighbour purity
############################
umap_input <- scale(expr_highconf); umap_input[is.na(umap_input)] <- 0
set.seed(1234)
um <- uwot::umap(umap_input, n_neighbors = 25, min_dist = 0.5, metric = "correlation",
                 ret_nn = TRUE, n_threads = 1, n_sgd_threads = 1, verbose = FALSE)
nn_idx <- um$nn$correlation$idx[, 2:(KNN_K + 1), drop = FALSE]   # column 1 is the sample itself
type_vec <- meta2$cancer_type
same <- matrix(type_vec[nn_idx], nrow = nrow(nn_idx)) == type_vec
purity_sample <- rowMeans(same)
umap_df <- data.frame(
  file_id = meta2$file_id, UMAP1 = um$embedding[, 1], UMAP2 = um$embedding[, 2],
  cancer_type = type_vec, organ_system = meta2$organ_system, project = meta2$project,
  telescope_mode = meta2$telescope_mode, library_selection = meta2$library_selection,
  centers = meta2$centers, knn15_same_type_frac = purity_sample)
wtsv(umap_df, "07_UMAP_high_confidence_coordinates_with_metadata.tsv")

p_type <- table(type_vec) / length(type_vec)
knn_tbl <- rbind(
  data.frame(cancer_type = "ALL_SAMPLES", n_samples = length(type_vec),
             mean_knn15_same_type = mean(purity_sample),
             chance = sum(p_type^2)),
  data.frame(cancer_type = names(p_type), n_samples = as.integer(table(type_vec)),
             mean_knn15_same_type = as.numeric(tapply(purity_sample, type_vec, mean)[names(p_type)]),
             chance = as.numeric((table(type_vec) - 1) / (length(type_vec) - 1))))
# Mean of the per-type means, so that AML does not carry the average.
knn_tbl <- rbind(knn_tbl, data.frame(
  cancer_type = "MEAN_OF_TYPES", n_samples = length(type_vec),
  mean_knn15_same_type = mean(tapply(purity_sample, type_vec, mean)),
  chance = mean((table(type_vec) - 1) / (length(type_vec) - 1))))
heme <- meta2$organ_system
knn_tbl$note <- ""
knn_organ <- mean(matrix(heme[nn_idx], nrow = nrow(nn_idx)) == heme)
knn_tbl <- rbind(knn_tbl, data.frame(cancer_type = "ORGAN_SYSTEM_hematologic_vs_solid",
  n_samples = length(heme), mean_knn15_same_type = knn_organ,
  chance = sum((table(heme) / length(heme))^2), note = "neighbours share organ system"))
wtsv(knn_tbl, "07b_knn15_cancer_type_purity.tsv")

############################
# 7. Cancer-type association (Kruskal-Wallis BH + Cohen's d)
############################
idx_valid <- meta2$cancer_type %in% valid_types
X <- expr_highconf[idx_valid, , drop = FALSE]
group <- factor(meta2$cancer_type[idx_valid])
message("Samples tested: ", nrow(X), " in ", nlevels(group), " cancer types")

kruskal_p <- apply(X, 2, function(x) {
  if (length(unique(x)) < 2) return(NA_real_)
  tryCatch(kruskal.test(x, group)$p.value, error = function(e) NA_real_)
})
kruskal_fdr_bh <- p.adjust(kruskal_p, method = "BH")

# Group-vs-rest statistics for every cancer type (pooled-SD Cohen's d).
long_list <- lapply(levels(group), function(g) {
  gb <- group == g
  n1 <- sum(gb); n0 <- sum(!gb)
  m1 <- colMeans(X[gb, , drop = FALSE]); m0 <- colMeans(X[!gb, , drop = FALSE])
  v1 <- colVars(X[gb, , drop = FALSE]);  v0 <- colVars(X[!gb, , drop = FALSE])
  sp <- sqrt(((n1 - 1) * v1 + (n0 - 1) * v0) / (n1 + n0 - 2))
  data.frame(locus = colnames(X), cancer_type = g, n_type = n1,
             mean_type_logCPM_TMM = m1, mean_rest_logCPM_TMM = m0,
             delta_mean_logCPM_TMM = m1 - m0, cohens_d = ifelse(sp > 0, (m1 - m0) / sp, NA_real_),
             within_var_type = v1)
})
long_tbl <- do.call(rbind, long_list)
wtsv(long_tbl, "06_cancer_type_vs_rest_long.tsv")

# Top cancer type = highest mean logCPM.
mean_mat <- sapply(long_list, function(d) d$mean_type_logCPM_TMM)
top_i <- max.col(mean_mat, ties.method = "first")
pick <- function(col) sapply(seq_along(top_i), function(j) long_list[[top_i[j]]][[col]][j])
assoc_tbl <- data.frame(
  locus = colnames(X), top_cancer_type = levels(group)[top_i],
  top_mean = pick("mean_type_logCPM_TMM"), rest_mean = pick("mean_rest_logCPM_TMM"),
  delta_mean = pick("delta_mean_logCPM_TMM"), cohens_d = pick("cohens_d"),
  kruskal_p = kruskal_p, kruskal_fdr_bh = kruskal_fdr_bh)
assoc_tbl$cancer_type_associated <- !is.na(assoc_tbl$kruskal_fdr_bh) & !is.na(assoc_tbl$cohens_d) &
  assoc_tbl$kruskal_fdr_bh < KRUSKAL_BH_CUTOFF & assoc_tbl$cohens_d > MIN_COHENS_D
assoc_tbl <- merge(assoc_tbl, loci[, c("locus", "family", "chrom", "start", "end", "strand", "length_bp")],
                   by = "locus", all.x = TRUE, sort = FALSE)
assoc_tbl <- assoc_tbl[order(-assoc_tbl$cancer_type_associated, assoc_tbl$kruskal_fdr_bh, -assoc_tbl$cohens_d), ]
wtsv(assoc_tbl, "05_cancer_type_associated_loci.tsv")
n_assoc <- sum(assoc_tbl$cancer_type_associated)
message("Cancer-type-associated loci: ", n_assoc, " / ", ncol(X))

a <- assoc_tbl[assoc_tbl$cancer_type_associated, ]
bubble <- data.frame(cancer_type = levels(group), n_samples = as.integer(table(group)))
bubble$organ_system <- ifelse(bubble$cancer_type %in% c("AML", "ALL"), "Hematologic", "Solid")
bubble$n_loci <- as.integer(table(factor(a$top_cancer_type, levels = levels(group))))
bubble$mean_abs_cohens_d <- as.numeric(tapply(abs(a$cohens_d), factor(a$top_cancer_type, levels = levels(group)), mean))
bubble$median_cohens_d <- as.numeric(tapply(a$cohens_d, factor(a$top_cancer_type, levels = levels(group)), median))
wtsv(bubble, "09_cancer_type_bubble_summary.tsv")

############################
# 8. Summary
############################
funnel <- data.frame(
  step = c("in_matrix", "quantified", "expressed", "high_confidence", "cancer_type_associated"),
  n_loci = c(n_loci_matrix, n_loci_quantified, length(biofilter_loci), length(highconf_loci), n_assoc),
  n_samples = c(nrow(meta2), nrow(meta2), nrow(meta2), nrow(meta2), nrow(X)))
wtsv(funnel, "00_filter_funnel.tsv")

summary_txt <- c(
  paste0("TARGET ", CLASS, " pipeline completed."),
  paste0("All eligible samples, no subsampling; stranded only = ", STRANDED_ONLY),
  paste0("Samples (one BAM per specimen, QC pass, tumor at diagnosis): ", nrow(meta2)),
  paste0("Cancer types: ", paste(type_counts$cancer_type, type_counts$n_samples, sep = "=", collapse = ", ")),
  paste0("Loci in matrix: ", n_loci_matrix, "; with any read in these samples: ", n_loci_quantified),
  paste0("Expressed loci (TPM + count support): ", length(biofilter_loci)),
  paste0("High-confidence loci: ", length(highconf_loci)),
  paste0("Cancer types tested (N >= ", MIN_GROUP_N, "): ", nlevels(group), "; samples: ", nrow(X)),
  paste0("Cancer-type-associated loci (KW BH < ", KRUSKAL_BH_CUTOFF, ", d > ", MIN_COHENS_D, "): ", n_assoc),
  paste0("Median Cohen's d of associated loci: ", round(median(a$cohens_d), 2),
         " (IQR ", round(quantile(a$cohens_d, 0.25), 2), "-", round(quantile(a$cohens_d, 0.75), 2), ")"),
  paste0("15-NN same-cancer-type fraction: ", round(mean(purity_sample), 3),
         " (chance ", round(sum(p_type^2), 3), ")"))
writeLines(summary_txt, file.path(OUTDIR, "00_pipeline_summary.txt"))
message(paste(summary_txt, collapse = "\n"))
