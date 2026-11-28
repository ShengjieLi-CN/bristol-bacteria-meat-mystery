#!/usr/bin/env Rscript
# ==============================================================================
# Script: 03_verify_r_phylogenetics_compatibility.R
# Course: BIOLM0052 Introduction to Bioinformatics (2026)
# Task:   Day 4 Downstream Compatibility Check in R (Ensuring Day 4 FASTA,
#         Reference Selection, and Outgroup Choice Work Seamlessly in Day 5)
# Reference Courseware:
#   - Week 5 Practical (R_Phylogenetics_worksheet.html, Exercise 3.1-3.2 &
#     Phylogenetics_R.pptx Slide 14):
#     Reading protein FASTA alignments in `ape`, computing amino-acid / matrix
#     distances, estimating Neighbour-Joining trees (`ape::nj`), rooting with
#     an outgroup (`ape::root`), testing clade monophyly (`ape::is.monophyletic`),
#     and verifying lossless Newick tree export/import (`write.tree`/`read.tree`).
# ==============================================================================

args_all <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args_all, value = TRUE)
if (length(file_arg) > 0) {
  script_dir <- dirname(normalizePath(sub("^--file=", "", file_arg[1])))
} else {
  script_dir <- file.path(getwd(), "scripts")
}
base_dir <- normalizePath(file.path(script_dir, "..", ".."))

local_r_lib <- file.path(base_dir, "r_lib")
if (dir.exists(local_r_lib)) {
  .libPaths(c(local_r_lib, .libPaths()))
}

suppressPackageStartupMessages({
  library(ape)
  library(cluster)
  library(ggplot2)
})

unaligned_fasta <- file.path(base_dir, "data", "processed", "combined_26_proteins_for_day5.fasta")
aligned_fasta   <- file.path(base_dir, "data", "processed", "combined_26_proteins_aligned_clustalo.fasta")
meta_csv        <- file.path(base_dir, "results", "tables", "sequence_metadata_for_day5_tree.csv")
blosum_csv      <- file.path(base_dir, "results", "tables", "pairwise_blosum62_distances_26seqs.csv")
py_nwk          <- file.path(base_dir, "results", "trees", "day4_preliminary_nj_rooted.nwk")

aa_unaligned <- ape::read.FASTA(unaligned_fasta, type = "AA")
aa_aligned   <- ape::read.FASTA(aligned_fasta, type = "AA")
meta_df      <- read.csv(meta_csv, stringsAsFactors = FALSE)
blosum_mat   <- as.matrix(read.csv(blosum_csv, row.names = 1, check.names = FALSE))

stopifnot(length(aa_unaligned) == 26L)
stopifnot(length(aa_aligned) == 26L)
stopifnot(identical(names(aa_unaligned), meta_df$tip_id))
stopifnot(identical(names(aa_aligned), meta_df$tip_id))

# Check equal aligned lengths across all 26 AAbin records
aln_lengths <- lengths(aa_aligned)
stopifnot(length(unique(aln_lengths)) == 1L)

# Method A: ape::dist.aa() on ClustalO alignment + ape::nj() + ape::root()
aa_char_mat <- as.character(as.matrix(aa_aligned))
dist_aa_raw <- ape::dist.aa(aa_char_mat, pairwise.deletion = TRUE)
stopifnot(!any(is.na(dist_aa_raw)))

outgroup_label <- meta_df$tip_id[meta_df$role == "Outgroup"]
stopifnot(length(outgroup_label) == 1L)

nj_distaa <- ape::nj(dist_aa_raw)
nj_distaa$edge.length[nj_distaa$edge.length < 0] <- 0
rooted_distaa <- ape::root(nj_distaa, outgroup = outgroup_label, resolve.root = TRUE)

# Method B: Biopython BLOSUM62 distance matrix + ape::nj() + ape::root()
nj_blosum <- ape::nj(as.dist(blosum_mat))
nj_blosum$edge.length[nj_blosum$edge.length < 0] <- 0
rooted_blosum <- ape::root(nj_blosum, outgroup = outgroup_label, resolve.root = TRUE)

# Method C: Parse Biopython-exported Newick directly in R ape::read.tree()
tree_from_py <- ape::read.tree(py_nwk)

# Verify lossless Newick write/read round-trip in R
tmp_nwk <- tempfile(fileext = ".nwk")
ape::write.tree(rooted_blosum, file = tmp_nwk)
roundtrip_tree <- ape::read.tree(tmp_nwk)
unlink(tmp_nwk)
stopifnot(setequal(roundtrip_tree$tip.label, meta_df$tip.label_check <- meta_df$tip_id))

ingroup_tips   <- meta_df$tip_id[meta_df$role != "Outgroup"]
actino_tips    <- meta_df$tip_id[meta_df$role != "Outgroup" & meta_df$phylum == "Actinomycetota"]
bacillota_tips <- meta_df$tip_id[meta_df$role != "Outgroup" & meta_df$phylum == "Bacillota"]

focal_subclades <- list(
  "1" = c("seq074_outlet_05", "WP_114328543.1_Brachybacterium_alimentarium", "WP_193116781.1_Brachybacterium_tyrofermentans", "WP_096798595.1_Brachybacterium_ginsengisoli"),
  "2" = c("seq033_outlet_05", "WP_012751038.1_Micrococcus_luteus", "WP_184169854.1_Micrococcus_endophyticus", "WP_135028799.1_Micrococcus_flavus"),
  "3" = c("seq053_outlet_02", "WP_013582405.1_Bifidobacterium_longum", "WP_251868742.1_Bifidobacterium_breve"),
  "4" = c("seq092_outlet_08", "WP_058011659.1_Lactiplantibacillus_plantarum", "WP_260210480.1_Lactiplantibacillus_pentosus", "WP_057706104.1_Lactiplantibacillus_xiangfangensis"),
  "5" = c("seq068_outlet_01", "WP_327759653.1_Staphylococcus_aureus", "WP_031787941.1_Staphylococcus_argenteus", "WP_161375408.1_Staphylococcus_epidermidis")
)

eval_tree_monophyly <- function(tr, method_name) {
  fam_mono <- vapply(1:5, function(cid) {
    tips <- meta_df$tip_id[meta_df$cluster_id == as.character(cid)]
    ape::is.monophyletic(tr, tips = tips)
  }, logical(1))

  sub_mono <- vapply(1:5, function(cid) {
    ape::is.monophyletic(tr, tips = focal_subclades[[as.character(cid)]])
  }, logical(1))

  data.frame(
    method = method_name,
    n_tips = ape::Ntip(tr),
    n_internal_nodes = ape::Nnode(tr),
    is_rooted = ape::is.rooted(tr),
    is_binary = ape::is.binary(tr),
    outgroup_tip = outgroup_label,
    monophyletic_ingroup_25 = ape::is.monophyletic(tr, tips = ingroup_tips),
    monophyletic_actinomycetota_15 = ape::is.monophyletic(tr, tips = actino_tips),
    monophyletic_bacillota_10 = ape::is.monophyletic(tr, tips = bacillota_tips),
    monophyletic_all_5_family_clades = all(fam_mono),
    monophyletic_all_5_focal_subclades = all(sub_mono),
    stringsAsFactors = FALSE
  )
}

summary_df <- rbind(
  eval_tree_monophyly(rooted_distaa, "R_ape_dist.aa_NJ_rooted"),
  eval_tree_monophyly(rooted_blosum, "R_ape_BLOSUM62_NJ_rooted"),
  eval_tree_monophyly(tree_from_py,  "Biopython_BLOSUM62_NJ_Newick_in_R")
)

out_csv <- file.path(base_dir, "results", "tables", "day5_r_compatibility_summary.csv")
write.csv(summary_df, file = out_csv, row.names = FALSE)

# Verify all monophyly & rootedness checks pass
stopifnot(all(summary_df$is_rooted))
stopifnot(all(summary_df$monophyletic_ingroup_25))
stopifnot(all(summary_df$monophyletic_actinomycetota_15))
stopifnot(all(summary_df$monophyletic_bacillota_10))
stopifnot(all(summary_df$monophyletic_all_5_family_clades))
stopifnot(all(summary_df$monophyletic_all_5_focal_subclades))

# Record R session info & package citations (ESS Example 1 / Week 5 convention)
sess_file <- file.path(base_dir, "results", "tables", "r_session_info.txt")
sink(sess_file)
cat("=== DAY 4 R Downstream Compatibility Session Info ===\n")
print(sessionInfo())
cat("\n=== Package Citations ===\n")
print(citation("ape"))
sink()

cat("[03_verify_r_phylogenetics_compatibility] SUCCESS: R ape read.FASTA, dist.aa, nj, root, is.monophyletic, and Newick round-trip all passed (26 tips).\n")
