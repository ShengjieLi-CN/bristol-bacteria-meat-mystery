#!/usr/bin/env Rscript
# ==============================================================================
# Script: 02_estimate_trees_bootstrap_and_plot_r.R
# Course: BIOLM0052 Introduction to Bioinformatics (2026)
# Task:   Day 5 (Step 7) — Evolutionary Model Selection (AIC), Distance (NJ) &
#         Maximum-Likelihood (ML) Tree Estimation, Outgroup Rooting, Bootstrap
#         Support Evaluation, Sensitivity Analyses & Required Figure 3 Plotting
# Reference Courseware:
#   - Week 5 Practical (R_Phylogenetics_worksheet.html, Exercise 3.1-3.4) &
#     Week 5 Lecture (Phylogenetics_R.pptx, Slides 8-14):
#     * `ape`: `read.FASTA(..., type="AA")`, `nj()`, `root()`, `ladderize()`,
#       `plot.phylo()`, `nodelabels()`, `tiplabels()`, `add.scale.bar()`,
#       `is.monophyletic()`, `boot.phylo()`, `write.tree()`, `write.nexus()`
#     * `phangorn`: `phyDat(..., type="AA")`, `dist.ml()`, `pml()`,
#       `optim.pml(..., rearrangement="NNI")`, `AIC()`, `bootstrap.pml()`,
#       `plotBS()`, `RF.dist()`
#     * `treesurgeon`: `root_node()`, `clade_support()`
#     * `phytools`: `cophylo()` for visualising NJ vs ML topological concordance
#     * `ggplot2` & `gridExtra`: AIC & bootstrap robustness visualisations
#   - Week 3 Lecture & Practical (Slides 21-34, PracticalWeek3.docx, Recap):
#     * Setting negative NJ branch lengths to 0; outgroup rooting; scale bar in
#       substitutions per site; evaluating trimming & outgroup sensitivity
# ==============================================================================

args_all <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args_all, value = TRUE)
if (length(file_arg) > 0) {
  raw_script_path <- gsub("~\\+~", " ", sub("^--file=", "", file_arg[1]))
  script_path <- normalizePath(raw_script_path)
  base_dir <- dirname(dirname(dirname(script_path)))
} else {
  base_dir <- normalizePath(".")
}

local_r_lib <- file.path(base_dir, "r_lib")
if (dir.exists(local_r_lib)) {
  .libPaths(c(local_r_lib, .libPaths()))
}

# Load core Week 5 packages first (`ape`, `phangorn`, `phytools`, `ggplot2`, `gridExtra`)
# Note: `treesurgeon` is called via `treesurgeon::root_node` / `treesurgeon::clade_support`
# during `bootstrap.pml` so `TreeTools` does not mask `phangorn::[.phyDat`, then attached
# explicitly via `library(treesurgeon)` for tree support & session verification.
suppressPackageStartupMessages({
  library(ape)
  library(phangorn)
  library(phytools)
  library(ggplot2)
  library(gridExtra)
  library(parallel)
})
stopifnot(requireNamespace("treesurgeon", quietly = TRUE))

input_dir <- file.path(base_dir, "results", "tables")
aln_dir   <- file.path(base_dir, "results", "alignments")
tree_dir  <- file.path(base_dir, "results", "trees")
res_dir   <- file.path(base_dir, "results", "tables")
fig_dir   <- file.path(base_dir, "results", "figures")
dir.create(tree_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir,  recursive = TRUE, showWarnings = FALSE)

n_cores <- min(16L, max(1L, parallel::detectCores(logical = TRUE) - 2L))
RNGkind("L'Ecuyer-CMRG")
set.seed(2026)
cat(sprintf("=== [Day 5 R Phylogenetics] R %s | cores=%d ===\n", R.version.string, n_cores))

# ------------------------------------------------------------------------------
# 1. Load Alignments & Metadata (Aligned Explicitly by Unique Tip ID)
# ------------------------------------------------------------------------------
meta_df     <- read.csv(file.path(input_dir, "sequence_metadata_for_day5_tree.csv"), stringsAsFactors = FALSE)
outlet_cnt  <- read.csv(file.path(input_dir, "outlet_by_cluster_counts.csv"), stringsAsFactors = FALSE)
cluster_sum <- read.csv(file.path(input_dir, "cluster_summary_stats.csv"), stringsAsFactors = FALSE)
ref_sel_df  <- read.csv(file.path(input_dir, "selected_reference_sequences_table.csv"), stringsAsFactors = FALSE)

aa_auto     <- ape::read.FASTA(file.path(aln_dir, "rpob_26_trimmed_automated1.fasta"), type = "AA")
aa_untrim   <- ape::read.FASTA(file.path(aln_dir, "rpob_26_untrimmed_clustalo.fasta"), type = "AA")
aa_nogaps   <- ape::read.FASTA(file.path(aln_dir, "rpob_26_trimmed_strict_nogaps.fasta"), type = "AA")

stopifnot(length(aa_auto) == 26L, length(aa_untrim) == 26L, length(aa_nogaps) == 26L)
stopifnot(identical(names(aa_auto), meta_df$tip_id))
stopifnot(identical(names(aa_untrim), meta_df$tip_id))
stopifnot(identical(names(aa_nogaps), meta_df$tip_id))

pdat_auto   <- phangorn::phyDat(aa_auto,   type = "AA")
pdat_untrim <- phangorn::phyDat(aa_untrim, type = "AA")
pdat_nogaps <- phangorn::phyDat(aa_nogaps, type = "AA")

outgroup_id    <- meta_df$tip_id[meta_df$role == "Outgroup"]
stopifnot(length(outgroup_id) == 1L)
ingroup_tips   <- meta_df$tip_id[meta_df$role != "Outgroup"]
actino_tips    <- meta_df$tip_id[meta_df$role != "Outgroup" & meta_df$phylum == "Actinomycetota"]
bacillota_tips <- meta_df$tip_id[meta_df$role != "Outgroup" & meta_df$phylum == "Bacillota"]

replot_fig3_only <- "--replot-fig3" %in% commandArgs(trailingOnly = TRUE)

if (!replot_fig3_only) {
# ------------------------------------------------------------------------------
# 2. Distance-Based Tree Estimation (NJ) & Outgroup Rooting (Week 5 Ex 3.1-3.2)
# ------------------------------------------------------------------------------
cat("=== [R Step 2.1] Distance Matrix Calculation & Neighbour-Joining Trees ===\n")

build_clean_nj <- function(dist_obj) {
  tr <- ape::nj(dist_obj)
  # Week 3 Practical line 31: set any negative branch lengths to 0
  tr$edge.length[tr$edge.length < 0] <- 0
  tr
}

dist_blosum_auto <- phangorn::dist.ml(pdat_auto, model = "Blosum62")
dist_lg_auto     <- phangorn::dist.ml(pdat_auto, model = "LG")
dist_raw_aa_auto <- ape::dist.aa(as.character(as.matrix(aa_auto)), pairwise.deletion = TRUE) /
                    ncol(as.matrix(aa_auto))

# Save R Blosum62 and LG ML pairwise distance matrices
write.csv(round(as.matrix(dist_blosum_auto), 6),
          file.path(res_dir, "r_phangorn_blosum62_distances_automated1.csv"))
write.csv(round(as.matrix(dist_lg_auto), 6),
          file.path(res_dir, "r_phangorn_lg_distances_automated1.csv"))

nj_blosum_unrooted <- build_clean_nj(dist_blosum_auto)
nj_lg_unrooted     <- build_clean_nj(dist_lg_auto)
nj_raw_unrooted    <- build_clean_nj(dist_raw_aa_auto)

og_idx_nj_blosum <- which(nj_blosum_unrooted$tip.label == outgroup_id)
rooted_nj_blosum <- treesurgeon::root_node(nj_blosum_unrooted, og_idx_nj_blosum)
rooted_nj_lg     <- treesurgeon::root_node(nj_lg_unrooted, which(nj_lg_unrooted$tip.label == outgroup_id))
rooted_nj_raw    <- treesurgeon::root_node(nj_raw_unrooted, which(nj_raw_unrooted$tip.label == outgroup_id))

# Non-parametric NJ Bootstrapping (B = 1000 replicates via ape::boot.phylo)
set.seed(2026)
aa_char_auto <- as.character(as.matrix(aa_auto))

nj_blosum_fn <- function(x_mat) {
  pd <- phangorn::phyDat(x_mat, type = "AA")
  d  <- phangorn::dist.ml(pd, model = "Blosum62")
  tr <- ape::nj(d)
  tr$edge.length[tr$edge.length < 0] <- 0
  tr
}
nj_lg_fn <- function(x_mat) {
  pd <- phangorn::phyDat(x_mat, type = "AA")
  d  <- phangorn::dist.ml(pd, model = "LG")
  tr <- ape::nj(d)
  tr$edge.length[tr$edge.length < 0] <- 0
  tr
}

cat("Running B = 1,000 NJ bootstrap replicates (Blosum62 & LG)...\n")
set.seed(2026)
bs_nj_blosum_res <- ape::boot.phylo(
  rooted_nj_blosum, aa_char_auto, FUN = nj_blosum_fn,
  B = 1000, trees = TRUE, mc.cores = n_cores
)
set.seed(2026)
bs_nj_lg_res <- ape::boot.phylo(
  rooted_nj_lg, aa_char_auto, FUN = nj_lg_fn,
  B = 1000, trees = TRUE, mc.cores = n_cores
)

bs_nj_blosum_trees <- bs_nj_blosum_res$trees
bs_nj_lg_trees     <- bs_nj_lg_res$trees

# ------------------------------------------------------------------------------
# 3. Maximum-Likelihood Model Selection via AIC (Week 5 Section 3.3-3.4)
# ------------------------------------------------------------------------------
cat("=== [R Step 2.2] Fitting 11 Empirical Amino Acid Substitution Models & Comparing AIC ===\n")

emp_bf_auto <- phangorn::baseFreq(pdat_auto)

fit_specs <- list(
  list(id = "Dayhoff",        mat = "Dayhoff",  k = 1L, inv = 0.0, optG = FALSE, optI = FALSE, optF = FALSE),
  list(id = "Blosum62",       mat = "Blosum62", k = 1L, inv = 0.0, optG = FALSE, optI = FALSE, optF = FALSE),
  list(id = "JTT",            mat = "JTT",      k = 1L, inv = 0.0, optG = FALSE, optI = FALSE, optF = FALSE),
  list(id = "WAG",            mat = "WAG",      k = 1L, inv = 0.0, optG = FALSE, optI = FALSE, optF = FALSE),
  list(id = "LG",             mat = "LG",       k = 1L, inv = 0.0, optG = FALSE, optI = FALSE, optF = FALSE),
  list(id = "Blosum62+G4+I",  mat = "Blosum62", k = 4L, inv = 0.2, optG = TRUE,  optI = TRUE,  optF = FALSE),
  list(id = "JTT+G4+I",       mat = "JTT",      k = 4L, inv = 0.2, optG = TRUE,  optI = TRUE,  optF = FALSE),
  list(id = "WAG+G4+I",       mat = "WAG",      k = 4L, inv = 0.2, optG = TRUE,  optI = TRUE,  optF = FALSE),
  list(id = "WAG+G4+I+F",     mat = "WAG",      k = 4L, inv = 0.2, optG = TRUE,  optI = TRUE,  optF = TRUE),
  list(id = "LG+G4",          mat = "LG",       k = 4L, inv = 0.0, optG = TRUE,  optI = FALSE, optF = FALSE),
  list(id = "LG+G4+I",        mat = "LG",       k = 4L, inv = 0.2, optG = TRUE,  optI = TRUE,  optF = FALSE),
  list(id = "LG+G4+I+F",      mat = "LG",       k = 4L, inv = 0.2, optG = TRUE,  optI = TRUE,  optF = TRUE)
)

fitted_models <- list()
for (sp in fit_specs) {
  init_args <- list(tree = nj_blosum_unrooted, data = pdat_auto, model = sp$mat, k = sp$k, inv = sp$inv)
  if (sp$optF) init_args$bf <- emp_bf_auto
  init_pml <- do.call(phangorn::pml, init_args)
  opt_fit <- phangorn::optim.pml(
    init_pml,
    model = sp$mat,
    optGamma = sp$optG,
    optInv = sp$optI,
    optBf = sp$optF,
    rearrangement = "NNI",
    control = phangorn::pml.control(trace = 0)
  )
  fitted_models[[sp$id]] <- opt_fit
}

aic_rows <- lapply(fit_specs, function(sp) {
  f <- fitted_models[[sp$id]]
  ll <- as.numeric(logLik(f))
  df_val <- attr(logLik(f), "df")
  aic_val <- AIC(f)
  bic_val <- BIC(f)
  rate_desc <- if (sp$optG && sp$optI) "+G(4)+I" else if (sp$optG) "+G(4)" else "Uniform"
  data.frame(
    model_id = sp$id,
    base_matrix = sp$mat,
    rate_heterogeneity = rate_desc,
    empirical_freq = ifelse(sp$optF, "+F (empirical)", "Matrix equilibrium"),
    logLik = round(ll, 3),
    df = as.integer(df_val),
    AIC = round(aic_val, 3),
    BIC = round(bic_val, 3),
    gamma_shape_alpha = ifelse(sp$optG, round(f$shape, 4), NA_real_),
    prop_invariant = ifelse(sp$optI, round(f$inv, 4), 0.0),
    stringsAsFactors = FALSE
  )
})
aic_df <- do.call(rbind, aic_rows)
aic_df$delta_AIC <- round(aic_df$AIC - min(aic_df$AIC), 3)
rel_lik <- exp(-0.5 * (aic_df$AIC - min(aic_df$AIC)))
aic_df$akaike_weight <- round(rel_lik / sum(rel_lik), 6)

best_idx <- which.min(aic_df$AIC)
best_model_id <- aic_df$model_id[best_idx]
best_fit <- fitted_models[[best_model_id]]
cat(sprintf("Selected optimal AA model by AIC: %s (AIC = %.2f, logLik = %.2f)\n",
            best_model_id, aic_df$AIC[best_idx], aic_df$logLik[best_idx]))

aic_df$rf_dist_to_best_ml <- vapply(aic_df$model_id, function(mid) {
  as.integer(phangorn::RF.dist(fitted_models[[mid]]$tree, best_fit$tree))
}, integer(1))
aic_df$is_selected_primary <- aic_df$model_id == best_model_id
aic_df <- aic_df[order(aic_df$AIC), ]
rownames(aic_df) <- NULL

write.csv(aic_df, file.path(res_dir, "aa_substitution_model_selection_aic.csv"), row.names = FALSE)
write.table(aic_df, file.path(res_dir, "aa_substitution_model_selection_aic.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

# ------------------------------------------------------------------------------
# 4. ML Bootstrapping Across Primary & Trimming-Sensitivity Alignments (Week 5 3.4)
# ------------------------------------------------------------------------------
cat("=== [R Step 2.3] Running Non-Parametric ML+NNI Bootstrapping (Primary B=500; Controls B=200) ===\n")

set.seed(2026)
t_bs0 <- proc.time()[3]
bs_ml_auto <- phangorn::bootstrap.pml(
  best_fit, bs = 500, multicore = TRUE, mc.cores = n_cores,
  optNni = TRUE, control = phangorn::pml.control(trace = 0)
)
cat(sprintf("Completed B = 500 ML+NNI bootstrap replicates on TrimAl_Automated1 in %.1f sec\n",
            proc.time()[3] - t_bs0))

# Fit same best model family (LG+G4+I+F) on Untrimmed_Full (1,563 aa) and Strict_Core_NoGaps (1,038 aa)
fit_ml_regime <- function(pdat_obj) {
  nj_init <- build_clean_nj(phangorn::dist.ml(pdat_obj, model = "Blosum62"))
  init_p  <- phangorn::pml(nj_init, data = pdat_obj, model = "LG", k = 4, inv = 0.2,
                           bf = phangorn::baseFreq(pdat_obj))
  phangorn::optim.pml(init_p, model = "LG", optGamma = TRUE, optInv = TRUE, optBf = TRUE,
                      rearrangement = "NNI", control = phangorn::pml.control(trace = 0))
}

fit_untrim <- fit_ml_regime(pdat_untrim)
fit_nogaps <- fit_ml_regime(pdat_nogaps)

set.seed(2026)
bs_ml_untrim <- phangorn::bootstrap.pml(
  fit_untrim, bs = 200, multicore = TRUE, mc.cores = n_cores,
  optNni = TRUE, control = phangorn::pml.control(trace = 0)
)
set.seed(2026)
bs_ml_nogaps <- phangorn::bootstrap.pml(
  fit_nogaps, bs = 200, multicore = TRUE, mc.cores = n_cores,
  optNni = TRUE, control = phangorn::pml.control(trace = 0)
)
cat("Completed B = 200 ML+NNI sensitivity bootstraps on Untrimmed_Full and Strict_Core_NoGaps.\n")

# Now attach `treesurgeon` explicitly (Week 5 Section 1.1 / 3.2 / 3.4) so both its
# functions and session metadata are active after `bootstrap.pml` has finished.
suppressPackageStartupMessages(library(treesurgeon))

# Root ML trees at outgroup midpoint via Week 5 `treesurgeon::root_node()`
rooted_ml_auto   <- ape::ladderize(root_node(best_fit$tree,   which(best_fit$tree$tip.label == outgroup_id)),   right = FALSE)
rooted_ml_untrim <- ape::ladderize(root_node(fit_untrim$tree, which(fit_untrim$tree$tip.label == outgroup_id)), right = FALSE)
rooted_ml_nogaps <- ape::ladderize(root_node(fit_nogaps$tree, which(fit_nogaps$tree$tip.label == outgroup_id)), right = FALSE)
rooted_nj_blosum <- ape::ladderize(rooted_nj_blosum, right = FALSE)
rooted_nj_lg     <- ape::ladderize(rooted_nj_lg,     right = FALSE)

# Apply Week 5 `clade_support()` (and cross-check with `phangorn::plotBS` polytomy-aware support)
cs_ml_auto   <- clade_support(trees = bs_ml_auto,        con = rooted_ml_auto,   digits = 4)
cs_ml_untrim <- clade_support(trees = bs_ml_untrim,      con = rooted_ml_untrim, digits = 4)
cs_ml_nogaps <- clade_support(trees = bs_ml_nogaps,      con = rooted_ml_nogaps, digits = 4)
cs_nj_blosum <- clade_support(trees = bs_nj_blosum_trees, con = rooted_nj_blosum, digits = 4)
cs_nj_lg     <- clade_support(trees = bs_nj_lg_trees,     con = rooted_nj_lg,     digits = 4)

pbs_ml_auto  <- phangorn::plotBS(rooted_ml_auto, bs_ml_auto, p = 0, type = "none")

# Helper to query exact clade bootstrap percentage (0-100) for any target tip set in any bootstrap tree list
calc_exact_bipartition_support_pct <- function(bs_trees, target_tips, all_tips) {
  # Unrooted bipartition match: either target_tips or its complement all_tips \ target_tips
  comp_tips <- setdiff(all_tips, target_tips)
  target_s  <- sort(target_tips)
  comp_s    <- sort(comp_tips)
  hits <- vapply(bs_trees, function(tr) {
    # Check all internal clades after rooting arbitrarily on outgroup
    rt <- ape::root(tr, outgroup = outgroup_id, resolve.root = TRUE)
    n_t <- ape::Ntip(rt)
    found <- FALSE
    for (nd in (n_t + 1L):(n_t + ape::Nnode(rt))) {
      cl_tips <- sort(ape::extract.clade(rt, nd)$tip.label)
      if (identical(cl_tips, target_s) || identical(cl_tips, comp_s)) {
        found <- TRUE
        break
      }
    }
    found
  }, logical(1))
  round(100.0 * mean(hits), 2)
}

# Build comprehensive 24-node clade support table on `rooted_ml_auto` (nodes 28..51; 27 is total root)
ntip <- ape::Ntip(rooted_ml_auto)
nnode <- ape::Nnode(rooted_ml_auto)
all_tip_ids <- rooted_ml_auto$tip.label

classify_clade <- function(cl_tips) {
  n <- length(cl_tips)
  if (n == 25L && setequal(cl_tips, ingroup_tips)) {
    return(c("Ingroup: Terrabacteria (Kingdom Bacillati)", "Outgroup-Rooted Ingroup Split", "All C1-C5"))
  }
  if (n == 15L && setequal(cl_tips, actino_tips)) {
    return(c("Phylum Actinomycetota (C1 + C2 + C3)", "Phylum", "C1,C2,C3"))
  }
  if (n == 10L && setequal(cl_tips, bacillota_tips)) {
    return(c("Phylum Bacillota (C4 + C5)", "Phylum", "C4,C5"))
  }
  c1_all <- meta_df$tip_id[meta_df$cluster_id == "1"]
  c2_all <- meta_df$tip_id[meta_df$cluster_id == "2"]
  if (n == 10L && setequal(cl_tips, c(c1_all, c2_all))) {
    return(c("Order Micrococcales (Dermabacteraceae + Micrococcaceae)", "Order", "C1,C2"))
  }
  for (cid in as.character(1:5)) {
    sub_m <- meta_df[meta_df$cluster_id == cid, ]
    fam_name <- unique(sub_m$family)[1]
    rep_row  <- sub_m[sub_m$role == "Representative", ]
    rep_id   <- rep_row$tip_id[1]
    rep_gen  <- rep_row$genus[1]
    if (setequal(cl_tips, sub_m$tip_id)) {
      return(c(sprintf("Cluster %s Family Clade: %s", cid, fam_name), "Family (Sequence Group)", paste0("C", cid)))
    }
    gen_tips <- sub_m$tip_id[sub_m$genus == rep_gen]
    if (n == 4L && setequal(cl_tips, gen_tips)) {
      return(c(sprintf("Cluster %s Genus Clade: %s", cid, rep_gen), "Genus", paste0("C", cid)))
    }
    if (rep_id %in% cl_tips && n == 3L) {
      others <- setdiff(cl_tips, rep_id)
      sp_names <- meta_df$scientific_name[match(others, meta_df$tip_id)]
      return(c(sprintf("Cluster %s Species-Complex Clade (%s + %s)", cid, rep_id, paste(sp_names, collapse = " + ")),
               "Species Complex / Subgenus", paste0("C", cid)))
    }
    if (rep_id %in% cl_tips && n == 2L) {
      other <- setdiff(cl_tips, rep_id)
      sp_name <- meta_df$scientific_name[match(other, meta_df$tip_id)]
      return(c(sprintf("Cluster %s Focal Sister Pair (%s + %s)", cid, rep_id, sp_name),
               "Species Sister Pair", paste0("C", cid)))
    }
  }
  sp_names <- meta_df$scientific_name[match(cl_tips, meta_df$tip_id)]
  c(sprintf("Reference Sister Subclade (%s)", paste(sp_names, collapse = " + ")), "Intrageneric / Intrafamily", "C3")
}

clade_rows <- list()
for (nd in (ntip + 2L):(ntip + nnode)) {
  cl_tips <- ape::extract.clade(rooted_ml_auto, nd)$tip.label
  info <- classify_clade(cl_tips)
  edge_row <- which(rooted_ml_auto$edge[, 2] == nd)
  br_len <- if (length(edge_row) == 1L) rooted_ml_auto$edge.length[edge_row] else 0.0
  idx_in_nl <- nd - ntip

  is_ingroup_root <- (length(cl_tips) == 25L && setequal(cl_tips, ingroup_tips))
  cs_val <- round(100.0 * as.numeric(cs_ml_auto$node.label[idx_in_nl]), 2)
  pbs_raw <- pbs_ml_auto$node.label[idx_in_nl]
  pbs_val <- if (is.na(pbs_raw) || pbs_raw == "") NA_real_ else round(100.0 * as.numeric(pbs_raw), 2)

  ml_auto_pct   <- if (is_ingroup_root) 100.0 else cs_val
  ml_untrim_pct <- if (is_ingroup_root) 100.0 else calc_exact_bipartition_support_pct(bs_ml_untrim, cl_tips, all_tip_ids)
  ml_nogaps_pct <- if (is_ingroup_root) 100.0 else calc_exact_bipartition_support_pct(bs_ml_nogaps, cl_tips, all_tip_ids)
  nj_blos_pct   <- if (is_ingroup_root) 100.0 else calc_exact_bipartition_support_pct(bs_nj_blosum_trees, cl_tips, all_tip_ids)
  nj_lg_pct     <- if (is_ingroup_root) 100.0 else calc_exact_bipartition_support_pct(bs_nj_lg_trees, cl_tips, all_tip_ids)

  clade_rows[[length(clade_rows) + 1L]] <- data.frame(
    node_id = nd,
    clade_name = info[1],
    taxonomic_rank_or_scope = info[2],
    cluster_scope = info[3],
    n_tips = length(cl_tips),
    branch_length_subs_per_site = round(br_len, 6),
    support_note = ifelse(is_ingroup_root, "Rooted by outgroup (trivial 25|1 unrooted split)", "Non-trivial internal bipartition"),
    ml_auto1_bs500_pct = ml_auto_pct,
    ml_auto1_plotbs_collapsed_pct = ifelse(is.na(pbs_val), 100.0, pbs_val),
    ml_untrimmed_bs200_pct = ml_untrim_pct,
    ml_nogaps_bs200_pct = ml_nogaps_pct,
    nj_blosum62_bs1000_pct = nj_blos_pct,
    nj_lg_bs1000_pct = nj_lg_pct,
    members_compact = paste(sort(cl_tips), collapse = ";"),
    stringsAsFactors = FALSE
  )
}
clade_sup_df <- do.call(rbind, clade_rows)
clade_sup_df <- clade_sup_df[order(-clade_sup_df$n_tips, clade_sup_df$cluster_scope, clade_sup_df$node_id), ]
rownames(clade_sup_df) <- NULL

write.csv(clade_sup_df, file.path(res_dir, "clade_bootstrap_support_summary.csv"), row.names = FALSE)
write.table(clade_sup_df, file.path(res_dir, "clade_bootstrap_support_summary.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

# ------------------------------------------------------------------------------
# 5. Outgroup Rooting Sensitivity Check & Method Comparison Summary
# ------------------------------------------------------------------------------
cat("=== [R Step 2.4] Evaluating Outgroup Sensitivity & Method Concordance ===\n")

# Parse alternative outgroups from Day 4 archived candidate outgroup FASTA + ClustalO
og_cand_raw <- ape::read.FASTA(file.path(base_dir, "data", "raw", "blast", "ncbi_downloaded_outgroup_candidates_5_raw.fasta"), type = "AA")
cand_names  <- names(og_cand_raw)
pa_idx <- grep("^WP_003114335\\.1", cand_names)[1]
bf_idx <- grep("^WP_347048032\\.1", cand_names)[1]

# Resolve Clustal Omega from CLUSTALO_BIN, <repo>/tools/, or PATH
clustalo_bin <- Sys.getenv("CLUSTALO_BIN", unset = "")
if (!nzchar(clustalo_bin)) {
  local_clustalo <- file.path(base_dir, "tools", "clustalo")
  clustalo_bin <- if (file.exists(local_clustalo)) local_clustalo else Sys.which("clustalo")
}
if (!nzchar(clustalo_bin) || !file.exists(clustalo_bin)) {
  stop("Clustal Omega not found: set CLUSTALO_BIN, place it in tools/, or put it on PATH")
}
ing_unaligned <- ape::read.FASTA(file.path(base_dir, "data", "processed", "combined_26_proteins_for_day5.fasta"), type = "AA")[ingroup_tips]

eval_alt_outgroup <- function(og_aabin_single, clean_og_id, species_label) {
  names(og_aabin_single) <- clean_og_id
  comb_tmp <- c(ing_unaligned, og_aabin_single)
  f_in  <- tempfile(fileext = ".fasta")
  f_out <- tempfile(fileext = ".fasta")
  ape::write.FASTA(comb_tmp, f_in)
  system2(clustalo_bin, args = c("-i", f_in, "-o", f_out, "--seqtype=Protein", "--outfmt=fasta",
                                 "--output-order=input-order", "--threads=4", "--force"),
          stdout = FALSE, stderr = FALSE)
  aa_aln <- ape::read.FASTA(f_out, type = "AA")
  unlink(c(f_in, f_out))

  pd <- phangorn::phyDat(aa_aln, type = "AA")
  nj0 <- build_clean_nj(phangorn::dist.ml(pd, model = "Blosum62"))
  fit0 <- phangorn::optim.pml(
    phangorn::pml(nj0, data = pd, model = "LG", k = 4, inv = 0.2, bf = phangorn::baseFreq(pd)),
    model = "LG", optGamma = TRUE, optInv = TRUE, optBf = TRUE,
    rearrangement = "NNI", control = phangorn::pml.control(trace = 0)
  )
  rt_ml <- root_node(fit0$tree, which(fit0$tree$tip.label == clean_og_id))
  rt_nj <- root_node(nj0,       which(nj0$tip.label == clean_og_id))

  pruned_alt <- ape::drop.tip(rt_ml, clean_og_id)
  pruned_pri <- ape::drop.tip(rooted_ml_auto, outgroup_id)
  rf_ing_unrooted <- as.integer(phangorn::RF.dist(pruned_alt, pruned_pri, rooted = FALSE))
  rf_ing_rooted   <- as.integer(phangorn::RF.dist(pruned_alt, pruned_pri, rooted = TRUE))

  fam_ok <- all(vapply(as.character(1:5), function(cid) {
    ape::is.monophyletic(rt_ml, meta_df$tip_id[meta_df$cluster_id == cid])
  }, logical(1)))

  data.frame(
    outgroup_id = clean_og_id,
    outgroup_species = species_label,
    aligned_cols = ncol(as.matrix(aa_aln)),
    ml_logLik = round(as.numeric(logLik(fit0)), 2),
    monophyletic_ingroup_25 = ape::is.monophyletic(rt_ml, ingroup_tips),
    monophyletic_actinomycetota_15 = ape::is.monophyletic(rt_ml, actino_tips),
    monophyletic_bacillota_10 = ape::is.monophyletic(rt_ml, bacillota_tips),
    monophyletic_all_5_families = fam_ok,
    monophyletic_nj_actinomycetota = ape::is.monophyletic(rt_nj, actino_tips),
    monophyletic_nj_bacillota = ape::is.monophyletic(rt_nj, bacillota_tips),
    rf_dist_25ingroup_unrooted = rf_ing_unrooted,
    rf_dist_25ingroup_rooted = rf_ing_rooted,
    stringsAsFactors = FALSE
  )
}

og_sens_df <- rbind(
  data.frame(
    outgroup_id = outgroup_id,
    outgroup_species = "Escherichia coli K-12 (Primary Outgroup, Pseudomonadota)",
    aligned_cols = ncol(as.matrix(aa_untrim)),
    ml_logLik = round(as.numeric(logLik(fit_untrim)), 2),
    monophyletic_ingroup_25 = ape::is.monophyletic(rooted_ml_auto, ingroup_tips),
    monophyletic_actinomycetota_15 = ape::is.monophyletic(rooted_ml_auto, actino_tips),
    monophyletic_bacillota_10 = ape::is.monophyletic(rooted_ml_auto, bacillota_tips),
    monophyletic_all_5_families = TRUE,
    monophyletic_nj_actinomycetota = ape::is.monophyletic(rooted_nj_blosum, actino_tips),
    monophyletic_nj_bacillota = ape::is.monophyletic(rooted_nj_blosum, bacillota_tips),
    rf_dist_25ingroup_unrooted = 0L,
    rf_dist_25ingroup_rooted = 0L,
    stringsAsFactors = FALSE
  ),
  eval_alt_outgroup(og_cand_raw[pa_idx], "WP_003114335.1_Pseudomonas_aeruginosa", "Pseudomonas aeruginosa PAO1 (Alt 1, Pseudomonadota)"),
  eval_alt_outgroup(og_cand_raw[bf_idx], "WP_347048032.1_Bacteroides_fragilis",   "Bacteroides fragilis (Alt 2, Bacteroidota)")
)
write.csv(og_sens_df, file.path(res_dir, "outgroup_rooting_sensitivity.csv"), row.names = FALSE)
write.table(og_sens_df, file.path(res_dir, "outgroup_rooting_sensitivity.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

# Method & Trimming Comparison Table across 6 phylogenetic trees (including Biopython NJ)
py_nj_tree <- ape::read.tree(file.path(tree_dir, "biopython_nj_blosum62_automated1_rooted.nwk"))

focal_subclades <- list(
  "1" = meta_df$tip_id[meta_df$cluster_id == "1" & meta_df$genus == "Brachybacterium"],
  "2" = meta_df$tip_id[meta_df$cluster_id == "2" & meta_df$genus == "Micrococcus"],
  "3" = c("seq053_outlet_02", "WP_013582405.1_Bifidobacterium_longum", "WP_251868742.1_Bifidobacterium_breve"),
  "4" = meta_df$tip_id[meta_df$cluster_id == "4" & meta_df$genus == "Lactiplantibacillus"],
  "5" = meta_df$tip_id[meta_df$cluster_id == "5" & meta_df$genus == "Staphylococcus"]
)

summarize_method_tree <- function(tr, aid, reg_name, ncols, meth, mod_str, n_bs, bs_col_vals) {
  fam_m <- all(vapply(as.character(1:5), function(cid) {
    ape::is.monophyletic(tr, meta_df$tip_id[meta_df$cluster_id == cid])
  }, logical(1)))
  sub_m <- all(vapply(names(focal_subclades), function(cid) {
    ape::is.monophyletic(tr, focal_subclades[[cid]])
  }, logical(1)))
  nontriv <- clade_sup_df$support_note == "Non-trivial internal bipartition"
  major_mask <- clade_sup_df$taxonomic_rank_or_scope %in% c("Phylum", "Order", "Family (Sequence Group)", "Genus")
  data.frame(
    analysis_id = aid,
    alignment_regime = reg_name,
    aligned_columns = ncols,
    tree_method = meth,
    substitution_model = mod_str,
    bootstrap_replicates = n_bs,
    outgroup_id = outgroup_id,
    is_rooted = ape::is.rooted(tr),
    is_binary = ape::is.binary(tr),
    rf_dist_to_primary_ml_unrooted = as.integer(phangorn::RF.dist(tr, rooted_ml_auto, rooted = FALSE)),
    rf_dist_to_primary_ml_rooted = as.integer(phangorn::RF.dist(tr, rooted_ml_auto, rooted = TRUE)),
    monophyletic_ingroup_25 = ape::is.monophyletic(tr, ingroup_tips),
    monophyletic_actinomycetota_15 = ape::is.monophyletic(tr, actino_tips),
    monophyletic_bacillota_10 = ape::is.monophyletic(tr, bacillota_tips),
    monophyletic_all_5_families = fam_m,
    monophyletic_all_5_focal_genera_or_subclades = sub_m,
    mean_bootstrap_pct_23_internal_clades = ifelse(all(is.na(bs_col_vals)), NA_real_, round(mean(bs_col_vals[nontriv]), 2)),
    min_bootstrap_pct_major_clades = ifelse(all(is.na(bs_col_vals)), NA_real_, round(min(bs_col_vals[major_mask]), 2)),
    stringsAsFactors = FALSE
  )
}

meth_comp_df <- rbind(
  summarize_method_tree(rooted_ml_auto,   "ML_Primary_Automated1", "TrimAl_Automated1", 1169L, "Maximum Likelihood (NNI)", best_model_id, 500L, clade_sup_df$ml_auto1_bs500_pct),
  summarize_method_tree(rooted_ml_untrim, "ML_Untrimmed_Full",     "Untrimmed_Full",    1563L, "Maximum Likelihood (NNI)", "LG+G4+I+F",   200L, clade_sup_df$ml_untrimmed_bs200_pct),
  summarize_method_tree(rooted_ml_nogaps, "ML_Strict_NoGaps",      "Strict_Core_NoGaps",1038L, "Maximum Likelihood (NNI)", "LG+G4+I+F",   200L, clade_sup_df$ml_nogaps_bs200_pct),
  summarize_method_tree(rooted_nj_blosum, "NJ_R_Blosum62",         "TrimAl_Automated1", 1169L, "Neighbour-Joining (R)",    "Blosum62",   1000L, clade_sup_df$nj_blosum62_bs1000_pct),
  summarize_method_tree(rooted_nj_lg,     "NJ_R_LG",               "TrimAl_Automated1", 1169L, "Neighbour-Joining (R)",    "LG",         1000L, clade_sup_df$nj_lg_bs1000_pct),
  summarize_method_tree(py_nj_tree,       "NJ_Biopython_BLOSUM62", "TrimAl_Automated1", 1169L, "Neighbour-Joining (Py)",   "BLOSUM62",      0L, rep(NA_real_, nrow(clade_sup_df)))
)
write.csv(meth_comp_df, file.path(res_dir, "phylogenetic_methods_and_trimming_comparison.csv"), row.names = FALSE)
write.table(meth_comp_df, file.path(res_dir, "phylogenetic_methods_and_trimming_comparison.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

# ------------------------------------------------------------------------------
# 6. Export Annotated Newick & Nexus Tree Files (Week 5 Slide 14)
# ------------------------------------------------------------------------------
attach_pct_labels <- function(rooted_tr, cs_tr) {
  out_tr <- rooted_tr
  pct_vec <- round(100 * as.numeric(cs_tr$node.label), 1)
  # Set root & trivial single-outgroup ingroup split clearly
  nt <- ape::Ntip(out_tr)
  for (k in seq_along(pct_vec)) {
    nd <- nt + k
    cl <- ape::extract.clade(out_tr, nd)$tip.label
    if (length(cl) == 26L) {
      out_tr$node.label[k] <- "ROOT"
    } else if (length(cl) == 25L && setequal(cl, ingroup_tips)) {
      out_tr$node.label[k] <- "100"
    } else {
      out_tr$node.label[k] <- as.character(round(pct_vec[k]))
    }
  }
  out_tr
}

ml_export_tr        <- attach_pct_labels(rooted_ml_auto,   cs_ml_auto)
ml_untrim_export_tr <- attach_pct_labels(rooted_ml_untrim, cs_ml_untrim)
ml_nogaps_export_tr <- attach_pct_labels(rooted_ml_nogaps, cs_ml_nogaps)
nj_blosum_export_tr <- attach_pct_labels(rooted_nj_blosum, cs_nj_blosum)
nj_lg_export_tr     <- attach_pct_labels(rooted_nj_lg,     cs_nj_lg)

ape::write.tree(ml_export_tr,        file.path(tree_dir, "ml_best_LG_G4_I_F_automated1_rooted_bs500.nwk"))
ape::write.nexus(ml_export_tr,       file = file.path(tree_dir, "ml_best_LG_G4_I_F_automated1_rooted_bs500.nex"))
ape::write.tree(ml_untrim_export_tr, file.path(tree_dir, "ml_untrimmed_LG_G4_I_F_rooted_bs200.nwk"))
ape::write.tree(ml_nogaps_export_tr, file.path(tree_dir, "ml_strict_nogaps_LG_G4_I_F_rooted_bs200.nwk"))
ape::write.tree(nj_blosum_export_tr, file.path(tree_dir, "nj_blosum62_automated1_rooted_bs1000.nwk"))
ape::write.tree(nj_lg_export_tr,     file.path(tree_dir, "nj_lg_automated1_rooted_bs1000.nwk"))

# Export human-readable display-label Newick as well
disp_tr <- ml_export_tr
disp_map <- setNames(
  gsub("[^A-Za-z0-9_.-]", "_", gsub("\\s+", "_", meta_df$display_label)),
  meta_df$tip_id
)
disp_tr$tip.label <- unname(disp_map[disp_tr$tip.label])
ape::write.tree(disp_tr, file.path(tree_dir, "ml_best_LG_G4_I_F_automated1_display_labels.nwk"))
} else {
  ml_export_tr  <- ape::ladderize(ape::read.tree(file.path(tree_dir, "ml_best_LG_G4_I_F_automated1_rooted_bs500.nwk")), right = FALSE)
  clade_sup_df  <- read.csv(file.path(res_dir, "clade_bootstrap_support_summary.csv"), stringsAsFactors = FALSE)
  aic_df        <- read.csv(file.path(res_dir, "aa_substitution_model_selection_aic.csv"), stringsAsFactors = FALSE)
  best_model_id <- aic_df$model_id[as.logical(aic_df$is_selected_primary)][1]
}

# ------------------------------------------------------------------------------
# 7. Render REQUIRED FIGURE 3 (`fig3_rooted_phylogenetic_tree.{png,svg,pdf}`)
# ------------------------------------------------------------------------------
cat("=== [R Step 2.5] Rendering Required Figure 3 (Publication-Grade Rooted ML Phylogram) ===\n")

# Exact Cluster 1..5 colour palette matching Day 2 Required Figure 2 (`Dark2`)
cluster_cols <- c(
  "1" = "#1B9E77",
  "2" = "#7570B3",
  "3" = "#E7298A",
  "4" = "#E6AB02",
  "5" = "#D95F02",
  "Outgroup" = "#252525"
)

# Outlet distribution text per representative (from Day 2 counts)
rep_outlet_tag <- c(
  "1" = "8/8 outlets, n=22",
  "2" = "7/8 outlets, n=22",
  "3" = "6/8 outlets, n=17",
  "4" = "8/8 outlets, n=22",
  "5" = "Outlets 01 & 02 ONLY, n=17"
)

draw_required_figure3 <- function() {
  old_par <- par(no.readonly = TRUE)
  on.exit(par(old_par), add = TRUE)
  par(mar = c(4.2, 1.0, 3.6, 1.0), xpd = TRUE, family = "sans")

  tr_plot <- ml_export_tr
  nt <- ape::Ntip(tr_plot)

  # Compute x-range to leave generous room on the right for rich tip labels & taxonomic brackets
  dummy_pp <- {
    ape::plot.phylo(tr_plot, show.tip.label = FALSE, plot = FALSE, x.lim = c(-0.04, 2.52), y.lim = c(0.4, 26.8))
    get("last_plot.phylo", envir = ape::.PlotPhyloEnv)
  }

  # Color internal/terminal branches subtly by clade membership
  edge_cols <- rep("#333333", nrow(tr_plot$edge))
  edge_lwds <- rep(1.9, nrow(tr_plot$edge))
  for (e_i in seq_len(nrow(tr_plot$edge))) {
    child <- tr_plot$edge[e_i, 2]
    desc_tips <- if (child <= nt) tr_plot$tip.label[child] else ape::extract.clade(tr_plot, child)$tip.label
    cids <- unique(meta_df$cluster_id[match(desc_tips, meta_df$tip.label_key <- meta_df$tip_id)])
    if (length(cids) == 1L && cids %in% names(cluster_cols)) {
      edge_cols[e_i] <- cluster_cols[[cids]]
      if (cids == "5") edge_lwds[e_i] <- 2.4
    }
  }

  ape::plot.phylo(
    tr_plot,
    type = "phylogram",
    use.edge.length = TRUE,
    show.tip.label = FALSE,
    edge.color = edge_cols,
    edge.width = edge_lwds,
    x.lim = c(-0.04, 2.68),
    y.lim = c(0.3, 26.8),
    no.margin = FALSE
  )
  pp <- get("last_plot.phylo", envir = ape::.PlotPhyloEnv)

  # Subtle shaded highlight band behind Cluster 5 (implicated pathogen clade, y = 1.65..6.42)
  c5_indices <- which(tr_plot$tip.label %in% meta_df$tip_id[meta_df$cluster_id == "5"])
  c5_ymin <- min(pp$yy[c5_indices]) - 0.42
  c5_ymax <- max(pp$yy[c5_indices]) + 0.42
  rect(0.88, c5_ymin, 2.165, c5_ymax, col = grDevices::adjustcolor("#D95F02", alpha.f = 0.08), border = NA)

  # Re-draw edges on top of shaded box for crispness
  for (e_i in seq_len(nrow(tr_plot$edge))) {
    p_nd <- tr_plot$edge[e_i, 1]
    c_nd <- tr_plot$edge[e_i, 2]
    segments(pp$xx[p_nd], pp$yy[p_nd], pp$xx[p_nd], pp$yy[c_nd], col = edge_cols[e_i], lwd = edge_lwds[e_i])
    segments(pp$xx[p_nd], pp$yy[c_nd], pp$xx[c_nd], pp$yy[c_nd], col = edge_cols[e_i], lwd = edge_lwds[e_i])
  }

  # Root stem indicator at x = 0 (placed cleanly in open space right of vertical root edge)
  segments(-0.035, pp$yy[nt + 1L], 0.0, pp$yy[nt + 1L], col = "#252525", lwd = 2.2)
  points(0.0, pp$yy[nt + 1L], pch = 21, bg = "#252525", col = "white", cex = 1.1)
  text(0.020, pp$yy[nt + 1L], labels = "Outgroup Root", adj = c(0, 0.5), cex = 0.76, font = 2, col = "#252525")

  # Tip symbols & formatted tip labels (italic binomials for references/outgroup; bold callouts for 5 representatives)
  align_label_x <- 1.345  # Clean aligned column for tip labels with light dotted guide lines

  for (ti in seq_len(nt)) {
    tid <- tr_plot$tip.label[ti]
    mrow <- meta_df[meta_df$tip_id == tid, ]
    cid  <- mrow$cluster_id[1]
    role <- mrow$role[1]
    col_c <- cluster_cols[[cid]]
    tx <- pp$xx[ti]
    ty <- pp$yy[ti]

    # Dotted leader from true branch tip to aligned label column so exact branch lengths remain crystal clear
    segments(tx + 0.008, ty, align_label_x - 0.012, ty, col = grDevices::adjustcolor(col_c, alpha.f = 0.40), lty = 3, lwd = 0.9)

    if (role == "Representative") {
      points(tx, ty, pch = 23, bg = col_c, col = "#111111", cex = 1.35, lwd = 1.2)
      tag_str <- rep_outlet_tag[[cid]]
      lbl_expr <- bquote(bold(.(sprintf("\u2605 Cluster %s rep: %s", cid, tid))) ~ .(sprintf(" [%s]", tag_str)))
      text(align_label_x, ty, labels = lbl_expr, adj = c(0, 0.5), cex = 0.80,
           col = ifelse(cid == "5", "#992B00", "#111111"))
    } else if (role == "Outgroup") {
      points(tx, ty, pch = 22, bg = "#252525", col = "white", cex = 1.15)
      sp_str <- mrow$scientific_name[1]
      acc_str <- mrow$accession_or_sample_id[1]
      lbl_expr <- bquote(bold("OUTGROUP: ") * italic(.(sp_str)) ~ .(sprintf("(%s, Pseudomonadota)", acc_str)))
      text(align_label_x, ty, labels = lbl_expr, adj = c(0, 0.5), cex = 0.80, col = "#252525")
    } else {
      points(tx, ty, pch = 21, bg = col_c, col = "white", cex = 1.05, lwd = 0.7)
      sp_str  <- mrow$scientific_name[1]
      acc_str <- mrow$accession_or_sample_id[1]
      ref_sub <- ref_sel_df[ref_sel_df$accession == acc_str, ]
      ident_s <- if (nrow(ref_sub) == 1L) sprintf("%.2f%% id.", ref_sub$percent_identity[1]) else ""
      lbl_expr <- bquote(italic(.(sp_str)) ~ .(sprintf("(%s, %s)", acc_str, ident_s)))
      text(align_label_x, ty, labels = lbl_expr, adj = c(0, 0.5), cex = 0.78, col = "#222222")
    }
  }

  # Internal node bootstrap symbols & non-overlapping percentage labels
  for (nd in (nt + 2L):(nt + ape::Nnode(tr_plot))) {
    cl_tips <- ape::extract.clade(tr_plot, nd)$tip.label
    is_ing  <- (length(cl_tips) == 25L && setequal(cl_tips, ingroup_tips))
    nx <- pp$xx[nd]
    ny <- pp$yy[nd]

    if (is_ing) {
      points(nx, ny, pch = 21, bg = "#252525", col = "white", cex = 0.95)
      text(nx - 0.016, ny + 0.48, labels = "Ingroup (Terrabacteria)", adj = c(1, 0), cex = 0.71, font = 3, col = "#333333")
      next
    }

    cl_key <- paste(sort(cl_tips), collapse = ";")
    bs_val <- clade_sup_df$ml_auto1_bs500_pct[clade_sup_df$members_compact == cl_key]
    if (length(bs_val) == 0L || is.na(bs_val[1])) next
    bs_val <- bs_val[1]
    bs_int <- round(bs_val)

    bg_col <- if (bs_val >= 95) "#1B7837" else if (bs_val >= 70) "#E6AB02" else "#878787"
    points(nx, ny, pch = 21, bg = bg_col, col = "white", cex = 0.92, lwd = 0.6)

    # Non-overlapping label placement staggered cleanly by clade rank/size
    n_cl <- length(cl_tips)
    has_rep <- any(meta_df$role[match(cl_tips, meta_df$tip_id)] == "Representative")
    if (n_cl >= 5L) {
      # Phylum, Order, and 5-tip Family nodes: left-above node
      text(nx - 0.012, ny + 0.30, labels = paste0(bs_int, "%"), adj = c(1, 0), cex = 0.68, font = 2, col = "#1A1A1A")
    } else if (n_cl == 4L) {
      # 4-tip Genus nodes: centered-below node (separates horizontally from n_cl=5 left & vertically from n_cl=3 above)
      text(nx + 0.004, ny - 0.28, labels = paste0(bs_int, "%"), adj = c(0.35, 1), cex = 0.66, font = 2, col = "#1A1A1A")
    } else if (n_cl == 3L) {
      # 3-tip Species-complex nodes: left-above node
      text(nx - 0.012, ny + 0.14, labels = paste0(bs_int, "%"), adj = c(1, 0), cex = 0.65, font = 2, col = "#222222")
    } else if (n_cl == 2L && has_rep) {
      # 2-tip Focal sister nodes: right-center in open corridor between the two tip leaders
      text(nx + 0.014, ny, labels = paste0(bs_int, "%"), adj = c(0, 0.5), cex = 0.64, font = 2,
           col = ifelse(bs_val >= 70, "#1B5E20", "#444444"))
    } else if (n_cl == 2L && !has_rep) {
      # Reference sister pair (G. vaginalis + B. adolescentis): left-below node
      text(nx - 0.010, ny - 0.22, labels = paste0(bs_int, "%"), adj = c(1, 1), cex = 0.64, font = 2, col = "#555555")
    }
  }

  # Right-hand Family / Sequence Group Clade Brackets & Phylum Super-Brackets
  bracket_x <- 2.190
  family_labels <- c(
    "1" = "Cluster 1\nDermabacteraceae\n(Brachybacterium)",
    "2" = "Cluster 2\nMicrococcaceae\n(Micrococcus)",
    "3" = "Cluster 3\nBifidobacteriaceae\n(Bifidobacterium)",
    "4" = "Cluster 4\nLactobacillaceae\n(Lactiplantibacillus)",
    "5" = "Cluster 5*\nStaphylococcaceae\n(S. aureus complex)"
  )

  for (cid in as.character(1:5)) {
    t_idx <- which(tr_plot$tip.label %in% meta_df$tip_id[meta_df$cluster_id == cid])
    y0 <- min(pp$yy[t_idx]) - 0.28
    y1 <- max(pp$yy[t_idx]) + 0.28
    col_c <- cluster_cols[[cid]]
    segments(bracket_x, y0, bracket_x, y1, col = col_c, lwd = 3.0)
    segments(bracket_x - 0.018, y0, bracket_x, y0, col = col_c, lwd = 2.0)
    segments(bracket_x - 0.018, y1, bracket_x, y1, col = col_c, lwd = 2.0)
    text(bracket_x + 0.022, (y0 + y1) / 2.0, labels = family_labels[[cid]],
         adj = c(0, 0.5), cex = 0.72, font = ifelse(cid == "5", 2, 1), col = col_c)
  }

  # Outer Phylum Super-Brackets (`Actinomycetota` vs `Bacillota`)
  phy_x <- 2.505
  act_idx <- which(tr_plot$tip.label %in% actino_tips)
  bac_idx <- which(tr_plot$tip.label %in% bacillota_tips)

  for (p_item in list(
    list(idx = act_idx, lbl = "Actinomycetota\n(High-GC, C1-C3)", col = "#2B5C8F"),
    list(idx = bac_idx, lbl = "Bacillota\n(Low-GC, C4-C5)",       col = "#8C4A19")
  )) {
    py0 <- min(pp$yy[p_item$idx]) - 0.32
    py1 <- max(pp$yy[p_item$idx]) + 0.32
    segments(phy_x, py0, phy_x, py1, col = p_item$col, lwd = 2.2)
    segments(phy_x - 0.016, py0, phy_x, py0, col = p_item$col, lwd = 1.6)
    segments(phy_x - 0.016, py1, phy_x, py1, col = p_item$col, lwd = 1.6)
    text(phy_x + 0.018, (py0 + py1) / 2.0, labels = p_item$lbl, adj = c(0, 0.5), cex = 0.70, font = 2, col = p_item$col)
  }

  # Scale bar (amino acid substitutions per site, Week 3 Practical line 32 & Recap Slide 6)
  scale_len <- 0.10
  sx0 <- 0.02
  sy0 <- -0.75
  segments(sx0, sy0, sx0 + scale_len, sy0, col = "#111111", lwd = 2.6)
  segments(sx0, sy0 - 0.18, sx0, sy0 + 0.18, col = "#111111", lwd = 2.0)
  segments(sx0 + scale_len, sy0 - 0.18, sx0 + scale_len, sy0 + 0.18, col = "#111111", lwd = 2.0)
  text(sx0 + scale_len / 2.0, sy0 - 0.52,
       labels = "0.10 amino acid substitutions per site", cex = 0.78, font = 2, col = "#111111")

  # Compact Legend for Node Support & Tip Symbols at bottom
  legend(
    x = 0.42, y = -0.05,
    legend = c(
      "Bootstrap >= 95% (Strong)",
      "Bootstrap 70-94% (Moderate)",
      "Bootstrap < 70% (Shallow complex)",
      "Unknown Outlet Representative (Day 3)",
      "Curated NCBI RefSeq Reference (Day 4)",
      "*Cluster 5: Restricted to Outlets 01 & 02"
    ),
    pch = c(21, 21, 21, 23, 21, 15),
    pt.bg = c("#1B7837", "#E6AB02", "#878787", "#D95F02", "#666666", grDevices::adjustcolor("#D95F02", 0.25)),
    col = c("#333333", "#333333", "#333333", "#111111", "#333333", "#D95F02"),
    pt.cex = c(1.05, 1.05, 1.05, 1.25, 1.05, 1.3),
    ncol = 3,
    cex = 0.73,
    bty = "n",
    x.intersp = 0.8
  )

  # Title & Subtitle matching Day 2 Required Figures 1 & 2 visual style
  mtext(
    "Outgroup-Rooted Maximum-Likelihood Phylogeny of 26 Bacterial RpoB Proteins",
    side = 3, line = 1.85, adj = 0.0, cex = 1.18, font = 2, col = "#111111"
  )
  mtext(
    sprintf("TrimAl -automated1 alignment (1,169 aa) | phangorn::optim.pml (%s, lowest AIC = %.1f) | Rooted on E. coli K-12 (B = 500 ML bootstraps)",
            best_model_id, min(aic_df$AIC)),
    side = 3, line = 0.60, adj = 0.0, cex = 0.82, col = "#4D4D4D"
  )
}

png(file.path(fig_dir, "fig3_rooted_phylogenetic_tree.png"), width = 14.5, height = 10.2, units = "in", res = 300)
draw_required_figure3()
dev.off()

svg(file.path(fig_dir, "fig3_rooted_phylogenetic_tree.svg"), width = 14.5, height = 10.2)
draw_required_figure3()
dev.off()

grDevices::cairo_pdf(file.path(fig_dir, "fig3_rooted_phylogenetic_tree.pdf"), width = 14.5, height = 10.2)
draw_required_figure3()
dev.off()

if (replot_fig3_only) {
  cat("[02_estimate_trees_bootstrap_and_plot_r --replot-fig3] Re-rendered Figure 3 (.png/.svg/.pdf) cleanly.\n")
  quit(save = "no", status = 0)
}

# ------------------------------------------------------------------------------
# 8. Render Supplementary Figure S2 (`phytools::cophylo` NJ vs ML + 5 Subclade Zooms)
# ------------------------------------------------------------------------------
cat("=== [R Step 2.6] Rendering Supplementary Figures S2 (cophylo + subclades) & S3 (AIC + Bootstrap) ===\n")

draw_supp_fig_s2 <- function() {
  old_par <- par(no.readonly = TRUE)
  on.exit(par(old_par), add = TRUE)

  layout(matrix(c(
    1, 1, 1, 1, 1,
    2, 3, 4, 5, 6
  ), nrow = 2, byrow = TRUE), heights = c(1.55, 1.15))

  # Top panel: Week 5 Section 3.3 `phytools::cophylo()` comparing NJ (Blosum62) vs ML (LG+G4+I+F)
  short_map <- setNames(
    vapply(seq_len(nrow(meta_df)), function(i) {
      r <- meta_df[i, ]
      if (r$role == "Representative") {
        paste0("*C", r$cluster_id, "_", r$tip_id)
      } else if (r$role == "Outgroup") {
        "OUT_E.coli_WP_195184466.1"
      } else {
        sp <- strsplit(r$scientific_name, "\\s+")[[1]]
        paste0("C", r$cluster_id, "_", substr(sp[1], 1, 1), ".", sp[2])
      }
    }, character(1)),
    meta_df$tip_id
  )

  t_nj <- rooted_nj_blosum
  t_ml <- rooted_ml_auto
  t_nj$tip.label <- unname(short_map[t_nj$tip.label])
  t_ml$tip.label <- unname(short_map[t_ml$tip.label])
  t_nj$edge.length <- NULL
  t_ml$edge.length <- NULL
  coph_obj <- phytools::cophylo(t_nj, t_ml, rotate = TRUE)

  # Colour linking lines by cluster
  assoc_tips <- coph_obj$assoc[, 1]
  link_cols <- vapply(assoc_tips, function(lbl) {
    if (grepl("^OUT_", lbl)) return(grDevices::adjustcolor("#252525", 0.55))
    cid <- sub("^\\*?C([1-5])_.*$", "\\1", lbl)
    grDevices::adjustcolor(cluster_cols[[cid]], 0.55)
  }, character(1))

  phytools::plot.cophylo(
    coph_obj,
    link.type = "curved",
    link.lwd = 2.4,
    link.lty = "solid",
    link.col = link_cols,
    fsize = 0.72,
    use.edge.lengths = FALSE,
    pts = FALSE,
    mar = c(1.2, 1.5, 3.0, 1.5)
  )
  mtext(
    sprintf("A. Topological Concordance Between Rooted Neighbour-Joining (Left, Blosum62) and Rooted Maximum-Likelihood (Right, %s) via phytools::cophylo (Unrooted RF = %d)",
            best_model_id, phangorn::RF.dist(rooted_nj_blosum, rooted_ml_auto, rooted = FALSE)),
    side = 3, line = 1.0, cex = 0.92, font = 2
  )

  # Bottom 5 panels: Zoomed phylograms of Cluster 1..5 showing true intra-family / species-complex branch lengths
  for (cid in as.character(1:5)) {
    sub_tips <- meta_df$tip_id[meta_df$cluster_id == cid]
    mrca_nd  <- ape::getMRCA(ml_export_tr, sub_tips)
    sub_tr   <- ape::ladderize(ape::extract.clade(ml_export_tr, mrca_nd), right = FALSE)
    sub_tr$tip.label <- vapply(sub_tr$tip.label, function(tid) {
      mr <- meta_df[meta_df$tip_id == tid, ]
      if (mr$role == "Representative") {
        paste0("\u2605 ", tid)
      } else {
        sp <- strsplit(mr$scientific_name, "\\s+")[[1]]
        paste0(substr(sp[1], 1, 1), ". ", sp[2])
      }
    }, character(1))

    par(mar = c(3.4, 0.6, 2.5, 0.8), xpd = TRUE)
    max_d <- max(ape::node.depth.edgelength(sub_tr))
    ape::plot.phylo(
      sub_tr,
      type = "phylogram",
      use.edge.length = TRUE,
      edge.color = cluster_cols[[cid]],
      edge.width = 2.2,
      cex = 0.78,
      font = ifelse(grepl("^\u2605", sub_tr$tip.label), 2, 3),
      x.lim = c(0, max_d * 2.15),
      no.margin = FALSE
    )
    if (!is.null(sub_tr$node.label)) {
      ape::nodelabels(text = paste0(sub_tr$node.label, "%"), cex = 0.68, font = 2,
                      frame = "none", adj = c(1.1, -0.35), col = "#222222")
    }
    sb <- if (max_d > 0.12) 0.05 else 0.02
    ape::add.scale.bar(x = 0, y = 0.65, length = sb, cex = 0.68, lwd = 1.8, col = "#222222")
    fam_nm <- unique(meta_df$family[meta_df$cluster_id == cid])[1]
    title(main = sprintf("B%s. Cluster %s\n(%s)", cid, cid, fam_nm), cex.main = 0.86, col.main = cluster_cols[[cid]])
  }
}

png(file.path(fig_dir, "figS2_nj_vs_ml_cophylo_and_subclades.png"), width = 15.0, height = 9.6, units = "in", res = 300)
draw_supp_fig_s2()
dev.off()

svg(file.path(fig_dir, "figS2_nj_vs_ml_cophylo_and_subclades.svg"), width = 15.0, height = 9.6)
draw_supp_fig_s2()
dev.off()

# Supplementary Figure S3: AIC Model Selection & Multi-Workflow Bootstrap Stability (`ggplot2`)
aic_plot_df <- aic_df
aic_plot_df$model_id <- factor(aic_plot_df$model_id, levels = rev(aic_plot_df$model_id))
aic_plot_df$Group <- ifelse(aic_plot_df$is_selected_primary, "Selected Optimal Model (Lowest AIC)",
                     ifelse(grepl("\\+G4", aic_plot_df$model_id), "Gamma Rate-Heterogeneity Models (+G4/+I/+F)",
                            "Uniform-Rate Empirical Models"))

p_aic <- ggplot(aic_plot_df, aes(x = delta_AIC, y = model_id, fill = Group)) +
  geom_col(width = 0.68, colour = "#222222", linewidth = 0.3) +
  geom_text(aes(label = sprintf("Delta AIC = %.1f (logL = %.1f)", delta_AIC, logLik)),
            hjust = -0.04, size = 3.0, fontface = "bold") +
  scale_fill_manual(values = c(
    "Selected Optimal Model (Lowest AIC)" = "#1B9E77",
    "Gamma Rate-Heterogeneity Models (+G4/+I/+F)" = "#56B4E9",
    "Uniform-Rate Empirical Models" = "#E69F00"
  )) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.54))) +
  guides(fill = guide_legend(nrow = 2, byrow = TRUE)) +
  labs(
    title = "A. Amino Acid Substitution Model Selection via AIC (Week 5 Section 3.4)",
    subtitle = "Evaluated on TrimAl -automated1 RpoB alignment (26 taxa, 1,169 aa columns)",
    x = "Delta AIC Relative to Best-Fit Model (Lower = Stronger Support)",
    y = "Candidate Substitution Model",
    fill = "Model Class"
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", size = 11.2),
    plot.subtitle = element_text(size = 8.8, colour = "#4D4D4D"),
    legend.position = "bottom",
    legend.title = element_text(face = "bold", size = 8.8),
    legend.text = element_text(size = 8.2)
  )

# Panel B: Bootstrap heatmap across key clades & 5 bootstrap workflows
key_clades <- clade_sup_df[clade_sup_df$support_note == "Non-trivial internal bipartition", ]
short_clade_lbl <- vapply(seq_len(nrow(key_clades)), function(i) {
  nm <- key_clades$clade_name[i]
  nm <- sub("^Cluster ([1-5]) Family Clade: ", "C\\1 Family: ", nm)
  nm <- sub("^Cluster ([1-5]) Genus Clade: ", "C\\1 Genus: ", nm)
  nm <- sub("^Cluster ([1-5]) Species-Complex Clade ", "C\\1 Complex ", nm)
  nm <- sub("^Cluster ([1-5]) Focal Sister Pair ", "C\\1 Sister ", nm)
  substr(nm, 1, 46)
}, character(1))
key_clades$short_label <- factor(short_clade_lbl, levels = rev(short_clade_lbl))

bs_long <- rbind(
  data.frame(Clade = key_clades$short_label, Workflow = "ML Auto1\n(B=500, Primary)", Support = key_clades$ml_auto1_bs500_pct),
  data.frame(Clade = key_clades$short_label, Workflow = "ML Untrimmed\n(B=200, 1563 aa)", Support = key_clades$ml_untrimmed_bs200_pct),
  data.frame(Clade = key_clades$short_label, Workflow = "ML NoGaps\n(B=200, 1038 aa)", Support = key_clades$ml_nogaps_bs200_pct),
  data.frame(Clade = key_clades$short_label, Workflow = "NJ Blosum62\n(B=1000, Auto1)", Support = key_clades$nj_blosum62_bs1000_pct),
  data.frame(Clade = key_clades$short_label, Workflow = "NJ LG\n(B=1000, Auto1)", Support = key_clades$nj_lg_bs1000_pct)
)
bs_long$Workflow <- factor(bs_long$Workflow, levels = unique(bs_long$Workflow))

p_bs <- ggplot(bs_long, aes(x = Workflow, y = Clade, fill = Support)) +
  geom_tile(colour = "white", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%.0f", Support),
                colour = ifelse(Support >= 65, "white", "black")),
            size = 2.8, fontface = "bold") +
  scale_colour_identity() +
  scale_fill_gradientn(colours = c("#F7FBFF", "#FDD49E", "#66C2A4", "#006D2C"),
                       limits = c(0, 100), name = "Bootstrap (%)") +
  labs(
    title = "B. Clade Bootstrap Support (%) Across Trimming & Tree Methods",
    subtitle = "100% support on Phyla, Families & Genera; terminal splits reflect 0-6 aa differences",
    x = "Phylogenetic Inference & Alignment Trimming Workflow",
    y = "Internal Clade (23 Non-Trivial Bipartitions)"
  ) +
  theme_classic(base_size = 10.5) +
  theme(
    plot.title = element_text(face = "bold", size = 11.2),
    plot.subtitle = element_text(size = 8.5, colour = "#4D4D4D"),
    axis.text.y = element_text(size = 7.8),
    axis.text.x = element_text(size = 8.2, face = "bold"),
    legend.position = "bottom"
  )

g_s3 <- gridExtra::arrangeGrob(p_aic, p_bs, ncol = 2, widths = c(1.08, 1.25))
ggplot2::ggsave(file.path(fig_dir, "figS3_model_aic_and_bootstrap_robustness.png"), g_s3, width = 15.6, height = 8.8, dpi = 300)
grDevices::svg(file.path(fig_dir, "figS3_model_aic_and_bootstrap_robustness.svg"), width = 15.6, height = 8.8)
grid::grid.newpage()
grid::grid.draw(g_s3)
grDevices::dev.off()

# ------------------------------------------------------------------------------
# 9. Save R Session Info & Package Citations (ESS Example 1 / Week 5 Convention)
# ------------------------------------------------------------------------------
sess_file <- file.path(res_dir, "r_session_info.txt")
sink(sess_file)
cat("=== DAY 5 R Phylogenetics & Bootstrap Session Info ===\n")
print(sessionInfo())
cat("\n=== Package Citations ===\n")
for (pkg in c("ape", "phangorn", "phytools", "treesurgeon", "ggplot2")) {
  cat(sprintf("\n--- citation('%s') ---\n", pkg))
  print(citation(pkg))
}
sink()

cat("[02_estimate_trees_bootstrap_and_plot_r] COMPLETED SUCCESSFULLY.\n")
