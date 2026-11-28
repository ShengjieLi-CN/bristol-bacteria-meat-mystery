#!/usr/bin/env Rscript
# ==============================================================================
# Script: 02_run_r_pcoa_kmeans_silhouette.R
# Course: BIOLM0052 Introduction to Bioinformatics (2026)
# Task:   Day 2 (Part 2 - Official R Implementation) - Distance Calculation,
#         PCoA, k-means Clustering, Silhouette Analysis, Tables & Figures
# Reference Courseware:
#   - Week 5 Practical (R_Phylogenetics_worksheet.html, Exercise 1.2-1.8 & 2.1-2.3):
#     * Reading DNA alignments & computing pairwise distances with `ape::read.dna()`
#       and `ape::dist.dna(aln_dna, model = "JC69" / "raw" / "K80", pairwise.deletion = ...)`
#     * Principal Coordinates Analysis: `cmdscale(jc_dist, k = 10, eig = TRUE)`
#     * k-means clustering: `kmeans(pcoa_coords, centers = k, nstart = 50)`
#     * Silhouette analysis: `cluster::silhouette(km_test$cluster, pcoa_dist)`
#     * Visualisation using `ggplot2` (`ggplot()`, `geom_point()`, `labs()`, `theme_classic()`)
#   - Embarrassingly Simple Stats (Example1_glm.Rmd - Example6_beetles.Rmd):
#     * `set.seed(123)` for reproducible k-means initialization
#     * Aligning coordinates and metadata by unique sequence ID
#     * Setting `outlet_id` and `Clusters` as ordered `factor` variables
#     * Recording `sessionInfo()` and package citations
# ==============================================================================

# Resolve repository root relative to this script (scripts/R/ -> repo root)
args_all <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args_all, value = TRUE)
if (length(file_arg) > 0) {
  raw_script_path <- gsub("~\\+~", " ", sub("^--file=", "", file_arg[1]))
  script_path <- normalizePath(raw_script_path)
  root_dir <- dirname(dirname(dirname(script_path)))
} else {
  root_dir <- normalizePath(".")
}

# Optional repository-local R library (r_lib/ is not committed; install packages normally)
local_r_lib <- file.path(root_dir, "r_lib")
if (dir.exists(local_r_lib)) {
  .libPaths(c(local_r_lib, .libPaths()))
}

suppressPackageStartupMessages({
  library(ape)
  library(ggplot2)
  library(cluster)
  library(gridExtra)
  library(stats)
  library(grDevices)
  library(utils)
})

input_dir <- file.path(root_dir, "data", "processed")
proc_dir  <- file.path(root_dir, "data", "processed")
res_dir   <- file.path(root_dir, "results", "tables")
fig_dir   <- file.path(root_dir, "results", "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

cat("=== [R Step 2.1] Loading Clustal Omega Alignment (ape::read.dna) & Day 1 Metadata ===\n")
cat("R Version:", R.version.string, "\n")
cat("ape Version:", as.character(packageVersion("ape")), "\n")
cat("ggplot2 Version:", as.character(packageVersion("ggplot2")), "\n")
cat("cluster Version:", as.character(packageVersion("cluster")), "\n")
cat("gridExtra Version:", as.character(packageVersion("gridExtra")), "\n")

# Load Clustal Omega aligned FASTA directly as an ape DNAbin matrix
aln_dna <- ape::read.dna(file.path(proc_dir, "all_sequences_aligned.fasta"), format = "fasta")
stopifnot(inherits(aln_dna, "DNAbin"), is.matrix(aln_dna))

# Load raw unaligned FASTA as DNAbin list (for M0 unaligned saturation control)
raw_dna_list <- ape::read.dna(file.path(input_dir, "all_sequences_combined.fasta"),
                              format = "fasta", as.matrix = FALSE)
sample_info <- read.csv(file.path(input_dir, "sample_info_table.csv"), stringsAsFactors = FALSE)

ids <- rownames(aln_dna)
N <- nrow(aln_dna)
aln_length <- ncol(aln_dna)
stopifnot(N == 100)
stopifnot(all(ids == names(raw_dna_list)))

# Align sample_info row order explicitly to `ids` (ESS Example 6 guideline)
sample_info <- sample_info[match(ids, sample_info$new_header), ]
stopifnot(all(sample_info$new_header == ids))

# ==============================================================================
# 2. Pairwise DNA Distance Calculation via ape::dist.dna() (Week 5 Section 1.3-1.8)
# ==============================================================================
cat("=== [R Step 2.2] Evaluating Pairwise Evolutionary Distances via ape::dist.dna() ===\n")

# Helper to count pairwise shared non-gap sites & complete gap-free columns on a DNAbin matrix
count_shared_sites <- function(dnabin_mat) {
  char_mat <- as.character(dnabin_mat)
  valid_num <- matrix(
    as.numeric(char_mat %in% c("a", "c", "g", "t", "A", "C", "G", "T")),
    nrow = nrow(char_mat),
    ncol = ncol(char_mat)
  )
  L_ij <- tcrossprod(valid_num)
  triu_sites <- L_ij[upper.tri(L_ij)]
  complete_sites <- sum(colSums(valid_num) == nrow(char_mat))
  list(
    pw_sites_min = as.integer(min(triu_sites)),
    pw_sites_max = as.integer(max(triu_sites)),
    complete_sites = as.integer(complete_sites)
  )
}

# M0: Unaligned right-padded control (demonstrating why MSA is mandatory before ape::dist.dna)
raw_char_list <- as.character(raw_dna_list)
max_raw_len <- max(vapply(raw_char_list, length, integer(1)))
raw_padded_mat <- do.call(rbind, lapply(raw_char_list, function(v) {
  pad_n <- max_raw_len - length(v)
  if (pad_n > 0) c(tolower(v), rep("-", pad_n)) else tolower(v)
}))
rownames(raw_padded_mat) <- names(raw_dna_list)
raw_padded_dnabin <- ape::as.DNAbin(raw_padded_mat)
sites_m0 <- count_shared_sites(raw_padded_dnabin)

m0_raw_dist <- ape::dist.dna(raw_padded_dnabin, model = "raw", pairwise.deletion = TRUE)
m0_jc_dist  <- ape::dist.dna(raw_padded_dnabin, model = "JC69", pairwise.deletion = TRUE)
m0_k80_dist <- ape::dist.dna(raw_padded_dnabin, model = "K80", pairwise.deletion = TRUE)
m0_jc_comp  <- ape::dist.dna(raw_padded_dnabin, model = "JC69", pairwise.deletion = FALSE)

m0_jc_vec   <- as.numeric(m0_jc_dist)
m0_nan_jc   <- sum(is.na(m0_jc_vec) | is.nan(m0_jc_vec) | is.infinite(m0_jc_vec))
m0_nan_k80  <- sum(is.na(as.numeric(m0_k80_dist)) | is.nan(as.numeric(m0_k80_dist)) | is.infinite(as.numeric(m0_k80_dist)))
m0_nan_comp <- sum(is.na(as.numeric(m0_jc_comp)) | is.nan(as.numeric(m0_jc_comp)) | is.infinite(as.numeric(m0_jc_comp)))

# M1-M5: Clustal Omega aligned DNA distances via ape::dist.dna()
sites_aln <- count_shared_sites(aln_dna)

# M1 (PRIMARY): JC69 with pairwise.deletion = TRUE (Week 5 Section 1.5 & 1.8)
jc_dist       <- ape::dist.dna(aln_dna, model = "JC69", pairwise.deletion = TRUE)
# M2: JC69 with complete deletion (pairwise.deletion = FALSE, ape::dist.dna default)
jc_dist_comp  <- ape::dist.dna(aln_dna, model = "JC69", pairwise.deletion = FALSE)
# M3: Raw p-distance with pairwise.deletion = TRUE (Week 5 Section 1.3)
raw_dist      <- ape::dist.dna(aln_dna, model = "raw",  pairwise.deletion = TRUE)
# M4: Kimura 2-parameter (K80) with pairwise.deletion = TRUE
k80_dist      <- ape::dist.dna(aln_dna, model = "K80",  pairwise.deletion = TRUE)
# M5: Raw p-distance with complete deletion (pairwise.deletion = FALSE)
raw_dist_comp <- ape::dist.dna(aln_dna, model = "raw",  pairwise.deletion = FALSE)

cat(sprintf("M0 (Unaligned control via ape::dist.dna): max raw p = %.4f, JC69 NaN/NA pairs = %d / 4950 (K80 = %d, Complete JC69 = %d)\n",
            max(as.numeric(m0_raw_dist), na.rm = TRUE), m0_nan_jc, m0_nan_k80, m0_nan_comp))
cat(sprintf("M1 (Clustal Omega DNA MSA, %d cols, ape::dist.dna JC69): pairwise shared sites = %d-%d bp, complete sites = %d bp, NaN pairs = %d\n",
            aln_length, sites_aln$pw_sites_min, sites_aln$pw_sites_max, sites_aln$complete_sites,
            sum(is.na(as.numeric(jc_dist)) | is.nan(as.numeric(jc_dist)))))

jc_mat  <- as.matrix(jc_dist)
raw_mat <- as.matrix(raw_dist)

# Save 100x100 JC69 and Raw distance matrices
write_dist_csv <- function(mat, filepath) {
  df_out <- data.frame(seq_header = rownames(mat), round(mat, 6), check.names = FALSE)
  write.csv(df_out, filepath, row.names = FALSE, quote = FALSE)
}
write_dist_csv(jc_mat,  file.path(res_dir, "pairwise_distances_jc69.csv"))
write_dist_csv(raw_mat, file.path(res_dir, "pairwise_distances_raw.csv"))

# ==============================================================================
# 3. Principal Coordinates Analysis (PCoA) in R (`stats::cmdscale`)
# ==============================================================================
run_pcoa_r <- function(dist_obj, k = 10) {
  res <- stats::cmdscale(dist_obj, k = k, eig = TRUE)
  pts <- res$points
  # Deterministic orientation of PCoA axes (largest-magnitude coordinate positive)
  for (col in seq_len(ncol(pts))) {
    max_i <- which.max(abs(pts[, col]))
    if (pts[max_i, col] < 0) {
      pts[, col] <- -pts[, col]
    }
  }
  colnames(pts) <- paste0("PCoA", seq_len(ncol(pts)))
  eig <- res$eig
  pos_eig <- eig[eig > 1e-12]
  neg_eig <- eig[eig < -1e-12]
  var_pct <- 100.0 * eig / sum(pos_eig)
  list(
    points = pts,
    eig = eig,
    var_pct = var_pct,
    pos_eig_sum = sum(pos_eig),
    n_neg_eig = length(neg_eig),
    neg_eig_abs_sum = sum(abs(neg_eig))
  )
}

cat("=== [R Step 2.3] Performing PCoA (cmdscale), k-means (kmeans) & Silhouette (cluster::silhouette) ===\n")
pcoa_m1 <- run_pcoa_r(jc_dist,       k = 10)
pcoa_m2 <- run_pcoa_r(jc_dist_comp,  k = 10)
pcoa_m3 <- run_pcoa_r(raw_dist,      k = 10)
pcoa_m4 <- run_pcoa_r(k80_dist,      k = 10)
pcoa_m5 <- run_pcoa_r(raw_dist_comp, k = 10)

# Save PCoA Eigenvalues Table
eig_df <- data.frame(
  axis = paste0("PCoA", 1:15),
  eigenvalue = round(pcoa_m1$eig[1:15], 6),
  variance_pct = round(pcoa_m1$var_pct[1:15], 4),
  cumulative_variance_pct = round(cumsum(pcoa_m1$var_pct[1:15]), 4)
)
write.csv(eig_df, file.path(res_dir, "pcoa_eigenvalues.csv"), row.names = FALSE, quote = FALSE)

cat(sprintf("PCoA1-4 variance explained (positive-eigenvalue basis): %.2f%%, %.2f%%, %.2f%%, %.2f%% (Cumulative = %.2f%%)\n",
            pcoa_m1$var_pct[1], pcoa_m1$var_pct[2], pcoa_m1$var_pct[3], pcoa_m1$var_pct[4], sum(pcoa_m1$var_pct[1:4])))
cat(sprintf("Non-Euclidean diagnostic: %d negative eigenvalues (sum |neg| = %.4f, %.2f%% of positive eigenvalue sum %.4f)\n",
            pcoa_m1$n_neg_eig, pcoa_m1$neg_eig_abs_sum,
            100 * pcoa_m1$neg_eig_abs_sum / pcoa_m1$pos_eig_sum, pcoa_m1$pos_eig_sum))

# ==============================================================================
# 4. k-means (Hartigan-Wong) & Silhouette Scan Across k = 2:10 in R
# ==============================================================================
k_values <- 2:10
d_pcoa10_m1 <- stats::dist(pcoa_m1$points[, 1:10])
d_pcoa4_m1  <- stats::dist(pcoa_m1$points[, 1:4])
d_pcoa2_m1  <- stats::dist(pcoa_m1$points[, 1:2])
d_pcoa10_m2 <- stats::dist(pcoa_m2$points[, 1:10])
d_pcoa10_m3 <- stats::dist(pcoa_m3$points[, 1:10])

sil_rows <- vector("list", length(k_values))
km_models_m1 <- vector("list", length(k_values))
sil_objs_m1  <- vector("list", length(k_values))

for (i in seq_along(k_values)) {
  kv <- k_values[i]

  set.seed(123)
  km_10 <- stats::kmeans(pcoa_m1$points[, 1:10], centers = kv, nstart = 50, iter.max = 100, algorithm = "Hartigan-Wong")
  sil_10   <- cluster::silhouette(km_10$cluster, d_pcoa10_m1)
  sil_full <- cluster::silhouette(km_10$cluster, jc_dist)
  km_models_m1[[i]] <- km_10
  sil_objs_m1[[i]]  <- sil_10

  set.seed(123)
  km_4 <- stats::kmeans(pcoa_m1$points[, 1:4], centers = kv, nstart = 50, iter.max = 100, algorithm = "Hartigan-Wong")
  sil_4 <- cluster::silhouette(km_4$cluster, d_pcoa4_m1)

  set.seed(123)
  km_2 <- stats::kmeans(pcoa_m1$points[, 1:2], centers = kv, nstart = 50, iter.max = 100, algorithm = "Hartigan-Wong")
  sil_2 <- cluster::silhouette(km_2$cluster, d_pcoa2_m1)

  set.seed(123)
  km_comp <- stats::kmeans(pcoa_m2$points[, 1:10], centers = kv, nstart = 50, iter.max = 100, algorithm = "Hartigan-Wong")
  sil_comp <- cluster::silhouette(km_comp$cluster, d_pcoa10_m2)

  set.seed(123)
  km_raw <- stats::kmeans(pcoa_m3$points[, 1:10], centers = kv, nstart = 50, iter.max = 100, algorithm = "Hartigan-Wong")
  sil_raw <- cluster::silhouette(km_raw$cluster, d_pcoa10_m3)

  sil_rows[[i]] <- data.frame(
    k = kv,
    min_cluster_size_pcoa10 = min(km_10$size),
    sil_jc69_pw_pcoa10_mean = round(mean(sil_10[, "sil_width"]), 4),
    sil_jc69_pw_pcoa10_min  = round(min(sil_10[, "sil_width"]), 4),
    sil_jc69_pw_pcoa10_max  = round(max(sil_10[, "sil_width"]), 4),
    wss_jc69_pw_pcoa10      = round(km_10$tot.withinss, 4),
    sil_jc69_pw_pcoa4_mean  = round(mean(sil_4[, "sil_width"]), 4),
    sil_jc69_pw_pcoa2_mean  = round(mean(sil_2[, "sil_width"]), 4),
    sil_jc69_pw_full_dist_mean = round(mean(sil_full[, "sil_width"]), 4),
    sil_jc69_comp_pcoa10_mean  = round(mean(sil_comp[, "sil_width"]), 4),
    sil_raw_pw_pcoa10_mean     = round(mean(sil_raw[, "sil_width"]), 4)
  )
}

sil_table <- do.call(rbind, sil_rows)
write.csv(sil_table, file.path(res_dir, "silhouette_by_k.csv"), row.names = FALSE, quote = FALSE)
print(sil_table)

# ==============================================================================
# 5. Dynamic Selection of optimal_k & Data-Driven Cluster Ordering
# ==============================================================================
opt_idx   <- which.max(sil_table$sil_jc69_pw_pcoa10_mean)
optimal_k <- sil_table$k[opt_idx]
cat(sprintf("\n>>> Dynamically selected optimal_k = %d (mean silhouette = %.4f on PCoA1-10) <<<\n",
            optimal_k, sil_table$sil_jc69_pw_pcoa10_mean[opt_idx]))

# Data-driven canonical cluster ordering (1..optimal_k) without hardcoded sequence IDs:
# Orders clusters by super-clade (centroid PCoA1 > 0) and then by cluster modal sequence length
# (ascending in PCoA1 < 0 super-clade, descending in PCoA1 > 0 super-clade).
order_clusters_data_driven <- function(raw_cl, pcoa_pts, lengths_bp) {
  u_cl <- sort(unique(raw_cl))
  cl_info <- lapply(u_cl, function(c_val) {
    idx <- which(raw_cl == c_val)
    p1_mean <- mean(pcoa_pts[idx, 1])
    tab_l <- sort(table(lengths_bp[idx]), decreasing = TRUE)
    modal_l <- as.integer(names(tab_l)[1])
    data.frame(
      raw_c = c_val,
      super_clade = ifelse(p1_mean > 0, 1L, 0L),
      sort_key = ifelse(p1_mean > 0, -modal_l, modal_l)
    )
  })
  cl_df <- do.call(rbind, cl_info)
  cl_df <- cl_df[order(cl_df$super_clade, cl_df$sort_key, cl_df$raw_c), ]
  mapping <- setNames(seq_len(nrow(cl_df)), as.character(cl_df$raw_c))
  as.integer(mapping[as.character(raw_cl)])
}

km_opt_raw   <- km_models_m1[[opt_idx]]
clusters_opt <- order_clusters_data_driven(km_opt_raw$cluster, pcoa_m1$points, sample_info$length_bp)
sil_opt_obj  <- cluster::silhouette(clusters_opt, d_pcoa10_m1)
sil_opt_vals <- sil_opt_obj[, "sil_width"]
neigh_opt    <- sil_opt_obj[, "neighbor"]

# Helper to compute Adjusted Rand Index (ARI) between two clusterings in R
calc_ari_r <- function(x, y) {
  tab <- table(x, y)
  comb2 <- function(n) ifelse(n >= 2, n * (n - 1) / 2, 0)
  sum_ij <- sum(comb2(tab))
  sum_i  <- sum(comb2(rowSums(tab)))
  sum_j  <- sum(comb2(colSums(tab)))
  tot    <- comb2(length(x))
  expected <- (sum_i * sum_j) / tot
  max_idx  <- 0.5 * (sum_i + sum_j)
  if (max_idx == expected) return(1.0)
  (sum_ij - expected) / (max_idx - expected)
}

# Compare all 6 ape::dist.dna() methods (M0..M5) in R
evaluate_method_row <- function(m_id, m_desc, aln_desc, del_desc, mod_desc,
                                dist_obj, pw_range_str, pcoa_obj) {
  d_vec <- as.numeric(dist_obj)
  nan_n <- sum(is.na(d_vec) | is.nan(d_vec) | is.infinite(d_vec))
  valid_d <- d_vec[!is.na(d_vec) & !is.nan(d_vec) & is.finite(d_vec)]

  if (is.null(pcoa_obj)) {
    return(data.frame(
      method_id = m_id,
      method_description = m_desc,
      alignment = aln_desc,
      missing_handling = del_desc,
      substitution_model = mod_desc,
      pairwise_sites_range = pw_range_str,
      nan_pairs = as.integer(nan_n),
      min_dist = round(min(valid_d), 4),
      max_dist = round(max(valid_d), 4),
      pcoa1_2_var_pct = "FAIL (NaN in cmdscale)",
      pcoa1_4_var_pct = "FAIL (NaN in cmdscale)",
      optimal_k_pcoa10 = "FAIL",
      mean_silhouette_opt_k = "FAIL",
      ari_vs_primary = "FAIL",
      stringsAsFactors = FALSE
    ))
  }

  d_euc <- stats::dist(pcoa_obj$points[, 1:10])
  s_by_k <- numeric(length(k_values))
  cl_by_k <- vector("list", length(k_values))
  for (ii in seq_along(k_values)) {
    set.seed(123)
    km_m <- stats::kmeans(pcoa_obj$points[, 1:10], centers = k_values[ii],
                          nstart = 50, iter.max = 100, algorithm = "Hartigan-Wong")
    sl_m <- cluster::silhouette(km_m$cluster, d_euc)
    s_by_k[ii] <- mean(sl_m[, "sil_width"])
    cl_by_k[[ii]] <- km_m$cluster
  }
  best_i <- which.max(s_by_k)
  best_k <- k_values[best_i]
  ord_cl <- order_clusters_data_driven(cl_by_k[[best_i]], pcoa_obj$points, sample_info$length_bp)
  ari_val <- calc_ari_r(clusters_opt, ord_cl)

  data.frame(
    method_id = m_id,
    method_description = m_desc,
    alignment = aln_desc,
    missing_handling = del_desc,
    substitution_model = mod_desc,
    pairwise_sites_range = pw_range_str,
    nan_pairs = as.integer(nan_n),
    min_dist = round(min(valid_d), 4),
    max_dist = round(max(valid_d), 4),
    pcoa1_2_var_pct = as.character(round(sum(pcoa_obj$var_pct[1:2]), 2)),
    pcoa1_4_var_pct = as.character(round(sum(pcoa_obj$var_pct[1:4]), 2)),
    optimal_k_pcoa10 = as.character(best_k),
    mean_silhouette_opt_k = as.character(round(s_by_k[best_i], 4)),
    ari_vs_primary = as.character(round(ari_val, 4)),
    stringsAsFactors = FALSE
  )
}

pw_range_m0   <- sprintf("%d-%d", sites_m0$pw_sites_min, sites_m0$pw_sites_max)
pw_range_aln  <- sprintf("%d-%d", sites_aln$pw_sites_min, sites_aln$pw_sites_max)
comp_range_aln <- sprintf("%d-%d", sites_aln$complete_sites, sites_aln$complete_sites)

methods_df <- rbind(
  evaluate_method_row("M0_Unaligned_Naive_JC69",
                      "Unaligned Positional Comparison + ape::dist.dna JC69",
                      sprintf("Unaligned (right-padded %d bp)", max_raw_len),
                      "pairwise.deletion = TRUE", "JC69", m0_jc_dist, pw_range_m0, NULL),
  evaluate_method_row("M1_ClustalO_MSA_JC69_Pairwise",
                      "Clustal Omega DNA MSA + ape::dist.dna JC69 (PRIMARY)",
                      sprintf("Clustal Omega DNA MSA (%d bp)", aln_length),
                      "pairwise.deletion = TRUE", "JC69", jc_dist, pw_range_aln, pcoa_m1),
  evaluate_method_row("M2_ClustalO_MSA_JC69_Complete",
                      "Clustal Omega DNA MSA + ape::dist.dna JC69 (Complete Deletion)",
                      sprintf("Clustal Omega DNA MSA (%d core bp)", sites_aln$complete_sites),
                      "pairwise.deletion = FALSE", "JC69", jc_dist_comp, comp_range_aln, pcoa_m2),
  evaluate_method_row("M3_ClustalO_MSA_Raw_Pairwise",
                      "Clustal Omega DNA MSA + ape::dist.dna Raw p-distance",
                      sprintf("Clustal Omega DNA MSA (%d bp)", aln_length),
                      "pairwise.deletion = TRUE", "raw (p-distance)", raw_dist, pw_range_aln, pcoa_m3),
  evaluate_method_row("M4_ClustalO_MSA_K80_Pairwise",
                      "Clustal Omega DNA MSA + ape::dist.dna Kimura 2-Parameter",
                      sprintf("Clustal Omega DNA MSA (%d bp)", aln_length),
                      "pairwise.deletion = TRUE", "K80 (Ts/Tv)", k80_dist, pw_range_aln, pcoa_m4),
  evaluate_method_row("M5_ClustalO_MSA_Raw_Complete",
                      "Clustal Omega DNA MSA + ape::dist.dna Raw (Complete Deletion)",
                      sprintf("Clustal Omega DNA MSA (%d core bp)", sites_aln$complete_sites),
                      "pairwise.deletion = FALSE", "raw (p-distance)", raw_dist_comp, comp_range_aln, pcoa_m5)
)
write.csv(methods_df, file.path(res_dir, "distance_methods_comparison.csv"), row.names = FALSE, quote = FALSE)
print(methods_df[, c("method_id", "pairwise_sites_range", "nan_pairs", "pcoa1_2_var_pct",
                     "pcoa1_4_var_pct", "optimal_k_pcoa10", "mean_silhouette_opt_k", "ari_vs_primary")])

# ==============================================================================
# 6. Merge PCoA Coordinates, Cluster Assignments & Metadata (ESS Example 6)
# ==============================================================================
centroids_10d <- lapply(seq_len(optimal_k), function(cid) {
  colMeans(pcoa_m1$points[clusters_opt == cid, 1:10, drop = FALSE])
})

# Compute 5' and 3' terminal gap counts in the Clustal Omega alignment
aln_strings <- apply(as.character(aln_dna), 1, function(r) toupper(paste0(r, collapse = "")))
lead_gaps <- vapply(aln_strings, function(s) {
  m <- regexpr("[^-]", s)
  if (m > 1) as.integer(m - 1L) else 0L
}, integer(1))
trail_gaps <- vapply(aln_strings, function(s) {
  n_tot <- nchar(s)
  s_trim <- sub("-+$", "", s)
  as.integer(n_tot - nchar(s_trim))
}, integer(1))

dist_to_cent <- numeric(N)
mean_within_jc <- numeric(N)
for (i in seq_len(N)) {
  cid <- clusters_opt[i]
  dist_to_cent[i] <- sqrt(sum((pcoa_m1$points[i, 1:10] - centroids_10d[[cid]])^2))
  same_idx <- setdiff(which(clusters_opt == cid), i)
  mean_within_jc[i] <- if (length(same_idx) > 0) mean(jc_mat[i, same_idx]) else 0.0
}

merged_df <- data.frame(
  seq_id = sample_info$seq_id,
  outlet_id = sample_info$outlet_id,
  new_header = ids,
  cluster_id = clusters_opt,
  cluster_label = paste0("Cluster ", clusters_opt),
  silhouette_width = round(sil_opt_vals, 4),
  nearest_neighbor_cluster = paste0("Cluster ", neigh_opt),
  dist_to_pcoa_centroid = round(dist_to_cent, 5),
  mean_within_cluster_jc69 = round(mean_within_jc, 5),
  length_bp = sample_info$length_bp,
  divisible_by_3 = sample_info$divisible_by_3,
  gc_content_pct = sample_info$gc_content_pct,
  aln_5p_gaps_bp = lead_gaps,
  aln_3p_gaps_bp = trail_gaps,
  round(pcoa_m1$points[, 1:10], 6),
  stringsAsFactors = FALSE
)

write.csv(merged_df, file.path(res_dir, "pcoa_coordinates_and_clusters.csv"), row.names = FALSE, quote = FALSE)
write.table(merged_df, file.path(res_dir, "pcoa_coordinates_and_clusters.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

# Per-Cluster Summary Statistics
cluster_sum_list <- lapply(seq_len(optimal_k), function(cid) {
  idx <- which(clusters_opt == cid)
  sub_df <- merged_df[idx, ]
  tab_l <- sort(table(sub_df$length_bp), decreasing = TRUE)
  modal_l <- as.integer(names(tab_l)[1])
  n_modal <- as.integer(tab_l[1])

  sub_jc  <- jc_mat[idx, idx, drop = FALSE]
  sub_raw <- raw_mat[idx, idx, drop = FALSE]
  jc_vals  <- sub_jc[upper.tri(sub_jc)]
  raw_vals <- sub_raw[upper.tri(sub_raw)]

  full_sub <- sub_df[sub_df$length_bp == modal_l, ]
  best_rep <- full_sub$new_header[which.min(full_sub$dist_to_pcoa_centroid)]
  outlets_p <- sort(unique(sub_df$outlet_id))

  data.frame(
    cluster_id = cid,
    cluster_label = paste0("Cluster ", cid),
    n_sequences = nrow(sub_df),
    modal_length_bp = modal_l,
    n_full_modal_length = n_modal,
    min_length_bp = min(sub_df$length_bp),
    max_length_bp = max(sub_df$length_bp),
    mean_gc_pct = round(mean(sub_df$gc_content_pct), 2),
    sd_gc_pct   = round(sd(sub_df$gc_content_pct), 2),
    min_gc_pct  = round(min(sub_df$gc_content_pct), 2),
    max_gc_pct  = round(max(sub_df$gc_content_pct), 2),
    within_raw_p_mean = round(mean(raw_vals), 4),
    within_raw_p_min  = round(min(raw_vals), 4),
    within_raw_p_max  = round(max(raw_vals), 4),
    within_jc69_mean  = round(mean(jc_vals), 4),
    within_jc69_min   = round(min(jc_vals), 4),
    within_jc69_max   = round(max(jc_vals), 4),
    mean_silhouette   = round(mean(sub_df$silhouette_width), 4),
    min_silhouette    = round(min(sub_df$silhouette_width), 4),
    max_silhouette    = round(max(sub_df$silhouette_width), 4),
    pcoa1_centroid    = round(centroids_10d[[cid]][1], 4),
    pcoa2_centroid    = round(centroids_10d[[cid]][2], 4),
    pcoa3_centroid    = round(centroids_10d[[cid]][3], 4),
    pcoa4_centroid    = round(centroids_10d[[cid]][4], 4),
    n_outlets_present = length(outlets_p),
    outlets_present   = paste(outlets_p, collapse = ";"),
    central_full_length_candidate = best_rep,
    stringsAsFactors = FALSE
  )
})
cluster_sum_df <- do.call(rbind, cluster_sum_list)
write.csv(cluster_sum_df, file.path(res_dir, "cluster_summary_stats.csv"), row.names = FALSE, quote = FALSE)

# Between-Cluster Distance Summary Table
bw_list <- list()
for (c1 in seq_len(optimal_k)) {
  idx1 <- which(clusters_opt == c1)
  for (c2 in c1:optimal_k) {
    idx2 <- which(clusters_opt == c2)
    if (c1 == c2) {
      m_jc <- jc_mat[idx1, idx1];  jc_v <- m_jc[upper.tri(m_jc)]
      m_rw <- raw_mat[idx1, idx1]; rw_v <- m_rw[upper.tri(m_rw)]
    } else {
      jc_v <- as.vector(jc_mat[idx1, idx2])
      rw_v <- as.vector(raw_mat[idx1, idx2])
    }
    bw_list[[length(bw_list) + 1]] <- data.frame(
      cluster_a = paste0("Cluster ", c1),
      cluster_b = paste0("Cluster ", c2),
      comparison_type = ifelse(c1 == c2, "Within-Cluster", "Between-Cluster"),
      n_pairs = length(jc_v),
      raw_p_mean = round(mean(rw_v), 4),
      raw_p_min  = round(min(rw_v), 4),
      raw_p_max  = round(max(rw_v), 4),
      jc69_mean  = round(mean(jc_v), 4),
      jc69_min   = round(min(jc_v), 4),
      jc69_max   = round(max(jc_v), 4),
      stringsAsFactors = FALSE
    )
  }
}
bw_df <- do.call(rbind, bw_list)
write.csv(bw_df, file.path(res_dir, "between_cluster_distances.csv"), row.names = FALSE, quote = FALSE)

# Outlet x Sequence Group Distribution Tables (ordered factors as in ESS Example 2/5)
outlet_fac  <- factor(merged_df$outlet_id, levels = paste0("outlet_0", 1:8))
cluster_fac <- factor(merged_df$cluster_id, levels = seq_len(optimal_k),
                      labels = paste0("Cluster_", seq_len(optimal_k)))
cont_tab    <- table(outlet_fac, cluster_fac)

count_mat <- as.data.frame.matrix(cont_tab)
count_df  <- data.frame(
  outlet_id = rownames(count_mat),
  count_mat,
  total_sequences = rowSums(count_mat),
  row.names = NULL,
  stringsAsFactors = FALSE
)
tot_row <- data.frame(
  outlet_id = "Total",
  as.data.frame(t(colSums(count_mat))),
  total_sequences = sum(count_mat),
  stringsAsFactors = FALSE
)
count_df_all <- rbind(count_df, tot_row)
write.csv(count_df_all, file.path(res_dir, "outlet_by_cluster_counts.csv"), row.names = FALSE, quote = FALSE)

prop_mat <- round(prop.table(as.matrix(count_mat), margin = 1) * 100.0, 2)
colnames(prop_mat) <- paste0(colnames(prop_mat), "_pct")
prop_df <- data.frame(
  outlet_id = rownames(prop_mat),
  as.data.frame.matrix(prop_mat),
  total_sequences = rowSums(count_mat),
  row.names = NULL,
  stringsAsFactors = FALSE
)
write.csv(prop_df, file.path(res_dir, "outlet_by_cluster_proportions.csv"), row.names = FALSE, quote = FALSE)

# ==============================================================================
# 7. High-Resolution Figures Rendered with ggplot2 (Week 5 Section 1.8 & 2.3)
# ==============================================================================
cat("=== [R Step 2.4] Rendering PCoA, Silhouette & Distribution Figures with ggplot2 ===\n")

outlet_levels <- paste0("outlet_0", 1:8)
outlet_cols <- c(
  outlet_01 = "#D55E00",
  outlet_02 = "#0072B2",
  outlet_03 = "#009E73",
  outlet_04 = "#CC79A7",
  outlet_05 = "#E69F00",
  outlet_06 = "#56B4E9",
  outlet_07 = "#F0E442",
  outlet_08 = "#332288"
)
outlet_leg_labels <- setNames(
  sprintf("%s (n=%d)", rownames(count_mat), rowSums(count_mat)),
  rownames(count_mat)
)

cluster_levels <- paste0("Cluster ", seq_len(optimal_k))
cluster_cols_vec <- c("#1B9E77", "#7570B3", "#E7298A", "#E6AB02", "#D95F02",
                      "#66A61E", "#A6761D", "#666666")[seq_len(optimal_k)]
cluster_cols <- setNames(cluster_cols_vec, cluster_levels)
cluster_leg_labels <- setNames(
  sprintf("Cluster %d (n=%d, %d bp, GC %.1f%%)",
          cluster_sum_df$cluster_id,
          cluster_sum_df$n_sequences,
          cluster_sum_df$modal_length_bp,
          cluster_sum_df$mean_gc_pct),
  cluster_levels
)

# Prepare plotting data frame with ordered factors matching Week 5 (`pcoa_df$Clusters`)
pcoa_df <- merged_df
pcoa_df$Outlet   <- factor(pcoa_df$outlet_id, levels = outlet_levels)
pcoa_df$Clusters <- factor(pcoa_df$cluster_label, levels = cluster_levels)

# Centroid coordinates for Cluster annotations
cent_df <- data.frame(
  Clusters = factor(cluster_sum_df$cluster_label, levels = cluster_levels),
  PCoA1 = cluster_sum_df$pcoa1_centroid,
  PCoA2 = cluster_sum_df$pcoa2_centroid,
  PCoA3 = cluster_sum_df$pcoa3_centroid,
  PCoA4 = cluster_sum_df$pcoa4_centroid,
  stringsAsFactors = FALSE
)

# Non-overlapping label coordinates (with short leader segments) for PCoA1 vs PCoA2 and PCoA3 vs PCoA4
cent_df$lab_x12 <- cent_df$PCoA1 + c( 0.000,  0.000,  0.090, -0.035, -0.025)[seq_len(optimal_k)]
cent_df$lab_y12 <- cent_df$PCoA2 + c( 0.060, -0.055,  0.002,  0.040,  0.038)[seq_len(optimal_k)]
cent_df$lab_x34 <- cent_df$PCoA3 + c( 0.045,  0.045,  0.000,  0.005,  0.005)[seq_len(optimal_k)]
cent_df$lab_y34 <- cent_df$PCoA4 + c( 0.005,  0.000,  0.038,  0.042, -0.055)[seq_len(optimal_k)]

xlab12 <- sprintf("PCoA1 (%.1f%%)", pcoa_m1$var_pct[1])
ylab12 <- sprintf("PCoA2 (%.1f%%)", pcoa_m1$var_pct[2])
xlab34 <- sprintf("PCoA3 (%.1f%%)", pcoa_m1$var_pct[3])
ylab34 <- sprintf("PCoA4 (%.1f%%)", pcoa_m1$var_pct[4])

base_pcoa_theme <- theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", size = 13, hjust = 0),
    plot.subtitle = element_text(size = 9.5, colour = "#4D4D4D", hjust = 0),
    axis.title = element_text(face = "bold", size = 11),
    legend.title = element_text(face = "bold", size = 10.5),
    legend.text = element_text(size = 9.5),
    legend.key.height = unit(0.55, "cm"),
    plot.margin = margin(10, 14, 10, 10)
  )

# Figure 1: PCoA (Axes 1 & 2) Coloured by Food Outlet (ggplot2, Week 5 Section 1.8 & 2.3)
p_fig1 <- ggplot(pcoa_df, aes(x = PCoA1, y = PCoA2, fill = Outlet)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "#CCCCCC", linewidth = 0.6) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "#CCCCCC", linewidth = 0.6) +
  geom_point(shape = 21, size = 3.2, alpha = 0.92, colour = "#1A1A1A", stroke = 0.6) +
  scale_fill_manual(values = outlet_cols, labels = outlet_leg_labels, name = "Food Outlet") +
  scale_x_continuous(expand = expansion(mult = 0.12)) +
  scale_y_continuous(expand = expansion(mult = 0.12)) +
  labs(
    x = xlab12,
    y = ylab12,
    title = "Principal Coordinates Analysis (PCoA) Coloured by Food Outlet",
    subtitle = sprintf("ape::dist.dna (JC69, Clustal Omega %d cols, %d-%d shared bp) + stats::cmdscale",
                       aln_length, sites_aln$pw_sites_min, sites_aln$pw_sites_max)
  ) +
  base_pcoa_theme

ggsave(file.path(fig_dir, "fig1_pcoa_by_outlet.png"), plot = p_fig1,
       width = 9.5, height = 6.1, dpi = 220, bg = "white")
ggsave(file.path(fig_dir, "fig1_pcoa_by_outlet.svg"), plot = p_fig1,
       width = 9.5, height = 6.1, device = grDevices::svg, bg = "white")

# Figure 2: PCoA (Axes 1 & 2) Coloured by Inferred Sequence Group (ggplot2, Week 5 Section 2.3)
p_fig2 <- ggplot(pcoa_df, aes(x = PCoA1, y = PCoA2, fill = Clusters)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "#CCCCCC", linewidth = 0.6) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "#CCCCCC", linewidth = 0.6) +
  geom_point(shape = 21, size = 3.2, alpha = 0.92, colour = "#1A1A1A", stroke = 0.6) +
  geom_segment(data = cent_df, aes(x = PCoA1, y = PCoA2, xend = lab_x12, yend = lab_y12),
               inherit.aes = FALSE, colour = "#555555", linewidth = 0.45) +
  geom_point(data = cent_df, aes(x = PCoA1, y = PCoA2, fill = Clusters),
             shape = 23, size = 4.2, colour = "#000000", stroke = 1.1, show.legend = FALSE) +
  geom_label(data = cent_df, aes(x = lab_x12, y = lab_y12, label = Clusters),
             inherit.aes = FALSE, fontface = "bold", size = 3.5, colour = "#141414",
             fill = "white", alpha = 0.92, linewidth = 0.25, label.padding = unit(0.18, "lines")) +
  scale_fill_manual(values = cluster_cols, labels = cluster_leg_labels,
                    name = sprintf("Sequence Group (k=%d)", optimal_k)) +
  scale_x_continuous(expand = expansion(mult = 0.14)) +
  scale_y_continuous(expand = expansion(mult = 0.16)) +
  labs(
    x = xlab12,
    y = ylab12,
    title = "Principal Coordinates Analysis (PCoA) Coloured by Inferred Sequence Group",
    subtitle = sprintf("stats::kmeans (Hartigan-Wong, optimal_k = %d, mean silhouette = %.4f on PCoA1-10, set.seed = 123)",
                       optimal_k, sil_table$sil_jc69_pw_pcoa10_mean[opt_idx])
  ) +
  base_pcoa_theme

ggsave(file.path(fig_dir, "fig2_pcoa_by_cluster.png"), plot = p_fig2,
       width = 10.2, height = 6.1, dpi = 220, bg = "white")
ggsave(file.path(fig_dir, "fig2_pcoa_by_cluster.svg"), plot = p_fig2,
       width = 10.2, height = 6.1, device = grDevices::svg, bg = "white")

# Figure 3: 2x2 Composite comparing PCoA1 vs 2 and PCoA3 vs 4 (ggplot2, Week 5 Section 1.8)
compact_theme <- base_pcoa_theme +
  theme(
    plot.title = element_text(face = "bold", size = 11.5),
    plot.subtitle = element_text(size = 8.5, colour = "#4D4D4D"),
    axis.title = element_text(face = "bold", size = 10),
    legend.title = element_text(face = "bold", size = 9.5),
    legend.text = element_text(size = 8.5),
    legend.key.height = unit(0.45, "cm")
  )

p3_a <- p_fig1 +
  labs(
    title = "(A) PCoA Axes 1 vs 2 — Coloured by Food Outlet",
    subtitle = sprintf("Axes 1 & 2 explain %.2f%% of positive-eigenvalue variance", sum(pcoa_m1$var_pct[1:2]))
  ) + compact_theme

p3_b <- p_fig2 +
  labs(
    title = "(B) PCoA Axes 1 vs 2 — Coloured by Inferred Sequence Group",
    subtitle = "Clusters 4 & 5 separate on Axes 1-2; Clusters 1, 2 & 3 overlap here and separate on PCoA3-4 (Panel D)"
  ) + compact_theme

p3_c <- ggplot(pcoa_df, aes(x = PCoA3, y = PCoA4, fill = Outlet)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "#CCCCCC", linewidth = 0.6) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "#CCCCCC", linewidth = 0.6) +
  geom_point(shape = 21, size = 3.0, alpha = 0.92, colour = "#1A1A1A", stroke = 0.55) +
  scale_fill_manual(values = outlet_cols, labels = outlet_leg_labels, name = "Food Outlet") +
  scale_x_continuous(expand = expansion(mult = 0.14)) +
  scale_y_continuous(expand = expansion(mult = 0.14)) +
  labs(
    x = xlab34,
    y = ylab34,
    title = "(C) PCoA Axes 3 vs 4 — Coloured by Food Outlet",
    subtitle = sprintf("Axes 3 & 4 explain %.2f%% (PCoA1-4 cumulative = %.2f%%)",
                       sum(pcoa_m1$var_pct[3:4]), sum(pcoa_m1$var_pct[1:4]))
  ) + compact_theme

p3_d <- ggplot(pcoa_df, aes(x = PCoA3, y = PCoA4, fill = Clusters)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "#CCCCCC", linewidth = 0.6) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "#CCCCCC", linewidth = 0.6) +
  geom_point(shape = 21, size = 3.0, alpha = 0.92, colour = "#1A1A1A", stroke = 0.55) +
  geom_segment(data = cent_df, aes(x = PCoA3, y = PCoA4, xend = lab_x34, yend = lab_y34),
               inherit.aes = FALSE, colour = "#555555", linewidth = 0.45) +
  geom_point(data = cent_df, aes(x = PCoA3, y = PCoA4, fill = Clusters),
             shape = 23, size = 3.8, colour = "#000000", stroke = 1.0, show.legend = FALSE) +
  geom_label(data = cent_df, aes(x = lab_x34, y = lab_y34, label = Clusters),
             inherit.aes = FALSE, fontface = "bold", size = 3.2, colour = "#141414",
             fill = "white", alpha = 0.92, linewidth = 0.25, label.padding = unit(0.16, "lines")) +
  scale_fill_manual(values = cluster_cols, labels = cluster_leg_labels,
                    name = sprintf("Sequence Group (k=%d)", optimal_k)) +
  scale_x_continuous(expand = expansion(mult = 0.16)) +
  scale_y_continuous(expand = expansion(mult = 0.18)) +
  labs(
    x = xlab34,
    y = ylab34,
    title = "(D) PCoA Axes 3 vs 4 — Coloured by Inferred Sequence Group",
    subtitle = sprintf("PCoA3 separates Cluster 3 (+%.3f); PCoA4 separates Cluster 1 (+%.3f) vs Cluster 2 (%.3f)",
                       cluster_sum_df$pcoa3_centroid[3],
                       cluster_sum_df$pcoa4_centroid[1],
                       cluster_sum_df$pcoa4_centroid[2])
  ) + compact_theme

make_grid_grob <- function(..., ncol = 2) {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  gridExtra::arrangeGrob(..., ncol = ncol)
}

g_fig3 <- make_grid_grob(p3_a, p3_b, p3_c, p3_d, ncol = 2)
ggsave(file.path(fig_dir, "fig3_pcoa_axes12_and_34_comparison.png"), plot = g_fig3,
       width = 16.5, height = 10.2, dpi = 210, bg = "white")

# Figure 4: Silhouette Analysis (ggplot2 2-panel)
lbl_jc10 <- sprintf("JC69 + PCoA1-10 (Week 5 standard, max=%.4f at k=%d)",
                    max(sil_table$sil_jc69_pw_pcoa10_mean), optimal_k)
lbl_jc4  <- sprintf("JC69 + PCoA1-4 (%.2f%% var, max=%.4f at k=%d)",
                    sum(pcoa_m1$var_pct[1:4]), max(sil_table$sil_jc69_pw_pcoa4_mean), optimal_k)
lbl_raw  <- sprintf("Raw p-dist + PCoA1-10 (max=%.4f at k=%d)",
                    max(sil_table$sil_raw_pw_pcoa10_mean), optimal_k)

sil_long <- rbind(
  data.frame(k = sil_table$k, mean_sil = sil_table$sil_jc69_pw_pcoa10_mean,
             Series = lbl_jc10, stringsAsFactors = FALSE),
  data.frame(k = sil_table$k, mean_sil = sil_table$sil_jc69_pw_pcoa4_mean,
             Series = lbl_jc4, stringsAsFactors = FALSE),
  data.frame(k = sil_table$k, mean_sil = sil_table$sil_raw_pw_pcoa10_mean,
             Series = lbl_raw, stringsAsFactors = FALSE)
)
sil_long$Series <- factor(sil_long$Series, levels = c(lbl_jc10, lbl_jc4, lbl_raw))
sil_series_cols <- setNames(c("#0072B2", "#009E73", "#CC79A7"), c(lbl_jc10, lbl_jc4, lbl_raw))
sil_series_shps <- setNames(c(19, 17, 15), c(lbl_jc10, lbl_jc4, lbl_raw))

p4_a <- ggplot(sil_long, aes(x = k, y = mean_sil, colour = Series, shape = Series)) +
  geom_vline(xintercept = optimal_k, linetype = "dashed", colour = "#D95F02", linewidth = 0.9) +
  geom_line(linewidth = 1.05) +
  geom_point(size = 3.0) +
  annotate("text", x = optimal_k + 0.18, y = 0.98,
           label = sprintf("Optimal k = %d", optimal_k),
           colour = "#D95F02", fontface = "bold", hjust = 0, size = 3.8) +
  scale_x_continuous(breaks = k_values) +
  scale_y_continuous(limits = c(0.30, 1.00)) +
  scale_colour_manual(values = sil_series_cols, name = NULL) +
  scale_shape_manual(values = sil_series_shps, name = NULL) +
  labs(
    x = "Number of Clusters (k)",
    y = "Mean Silhouette Width",
    title = "(A) Choosing Optimal k via cluster::silhouette",
    subtitle = "k-means (Hartigan-Wong, nstart = 50, set.seed = 123) across k = 2..10"
  ) +
  base_pcoa_theme +
  theme(
    legend.position = "bottom",
    legend.direction = "vertical",
    legend.text = element_text(size = 8.8)
  )

ord_idx <- order(pcoa_df$cluster_id, -pcoa_df$silhouette_width)
sil_prof_df <- data.frame(
  rank_pos = rev(seq_len(N)),
  sil_width = pcoa_df$silhouette_width[ord_idx],
  Clusters = factor(pcoa_df$cluster_label[ord_idx], levels = cluster_levels)
)

p4_b <- ggplot(sil_prof_df, aes(x = rank_pos, y = sil_width, fill = Clusters)) +
  geom_col(width = 0.85) +
  geom_hline(yintercept = mean(pcoa_df$silhouette_width), linetype = "dashed",
             colour = "#C81414", linewidth = 0.9) +
  coord_flip() +
  scale_fill_manual(values = cluster_cols, name = "Sequence Group") +
  scale_y_continuous(limits = c(0, 1.0), expand = expansion(mult = c(0, 0.02))) +
  labs(
    x = sprintf("100 Bacterial Isolates (Grouped by Cluster 1..%d)", optimal_k),
    y = "Silhouette Width s(i)",
    title = sprintf("(B) Per-Sequence Silhouette Profile at k = %d", optimal_k),
    subtitle = sprintf("Mean s(i) = %.4f; Range = [%.4f, %.4f]; %d negative values",
                       mean(pcoa_df$silhouette_width), min(pcoa_df$silhouette_width),
                       max(pcoa_df$silhouette_width), sum(pcoa_df$silhouette_width < 0))
  ) +
  base_pcoa_theme +
  theme(
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    legend.position = "bottom",
    legend.title = element_blank(),
    legend.text = element_text(size = 8.8)
  ) +
  guides(fill = guide_legend(nrow = 1))

g_fig4 <- make_grid_grob(p4_a, p4_b, ncol = 2)
ggsave(file.path(fig_dir, "fig4_silhouette_analysis.png"), plot = g_fig4,
       width = 13.5, height = 6.2, dpi = 210, bg = "white")

# Figure 5: Outlet x Sequence Group Distribution (ggplot2 Stacked Bar Charts)
dist_long <- as.data.frame(cont_tab, stringsAsFactors = FALSE)
colnames(dist_long) <- c("outlet_id", "cluster_key", "count")
dist_long$Outlet <- factor(sub("outlet_", "Out_", dist_long$outlet_id),
                           levels = paste0("Out_0", 1:8))
dist_long$Clusters <- factor(sub("_", " ", dist_long$cluster_key), levels = cluster_levels)
outlet_totals <- rowSums(count_mat)
dist_long$pct <- 100.0 * dist_long$count / outlet_totals[dist_long$outlet_id]

p5_a <- ggplot(dist_long, aes(x = Outlet, y = count, fill = Clusters)) +
  geom_col(colour = "#FFFFFF", linewidth = 0.25) +
  scale_fill_manual(values = cluster_cols, name = "Sequence Group") +
  scale_y_continuous(limits = c(0, 16), breaks = seq(0, 16, 2), expand = expansion(mult = c(0, 0.03))) +
  labs(
    x = "Food Outlet",
    y = "Number of Bacterial Isolates",
    title = "(A) Sequence Group Counts by Food Outlet",
    subtitle = "Raw isolate counts per outlet (total n = 8 to 15 per outlet)"
  ) +
  base_pcoa_theme +
  theme(legend.position = "bottom", legend.title = element_blank()) +
  guides(fill = guide_legend(nrow = 1))

p5_b <- ggplot(dist_long, aes(x = Outlet, y = pct, fill = Clusters)) +
  geom_col(colour = "#FFFFFF", linewidth = 0.25) +
  scale_fill_manual(values = cluster_cols, name = "Sequence Group") +
  scale_y_continuous(limits = c(0, 105), breaks = seq(0, 100, 20), expand = expansion(mult = c(0, 0.03))) +
  labs(
    x = "Food Outlet",
    y = "Percentage of Outlet Isolates (%)",
    title = "(B) Sequence Group Proportions (%) by Food Outlet",
    subtitle = "Cluster 5 is restricted exclusively to outlet_01 (60.0%) and outlet_02 (53.3%)"
  ) +
  base_pcoa_theme +
  theme(legend.position = "bottom", legend.title = element_blank()) +
  guides(fill = guide_legend(nrow = 1))

g_fig5 <- make_grid_grob(p5_a, p5_b, ncol = 2)
ggsave(file.path(fig_dir, "fig5_outlet_cluster_distribution.png"), plot = g_fig5,
       width = 13.5, height = 6.0, dpi = 210, bg = "white")

# ==============================================================================
# 8. Save R Session Information & Citations (ESS Example 1 / Example 4)
# ==============================================================================
session_log <- file.path(res_dir, "r_session_info.txt")
sink(session_log)
cat("======================================================================\n")
cat("  BIOLM0052 DAY 2 — R Execution Environment & Session Information     \n")
cat("======================================================================\n\n")
print(sessionInfo())
cat("\n--- R Base & Attached Package Citations ---\n")
print(citation())
print(citation("ape"))
print(citation("ggplot2"))
print(citation("cluster"))
print(citation("gridExtra"))
sink()

cat("Saved R sessionInfo() and package citations to:", session_log, "\n")
cat("=== DONE: 02_run_r_pcoa_kmeans_silhouette.R completed successfully ===\n")
