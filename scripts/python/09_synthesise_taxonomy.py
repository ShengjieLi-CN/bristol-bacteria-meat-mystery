#!/usr/bin/env python3
"""
==============================================================================
Script: 03_synthesize_taxonomic_judgements.py
Course: BIOLM0052 Introduction to Bioinformatics (2026)
Task:   Day 5 — Synthesise Pairwise Amino Acid Differences, Phylogenetic
        Patristic Distances, Clade Bootstrap Support, Confident Lowest
        Taxonomic Ranks, Outlet Associations, and Multi-Layer Uncertainties
Reference Courseware:
  - Week 3 Lecture (Slides 30-34: Monophyly, Gene tree vs Species tree) &
    Week 3 Recap (Slides 6-7: Lowest confident taxonomic rank; single-gene limits)
  - Week 5 Practical (Exercise 2.3 & 3.1-3.4: Integrating clustering, phylogeny,
    bootstrap support, and biological uncertainty)
  - Week 8 Practical (Exercises 6 & 8.5: `pandas` `pd.merge`, `Bio.AlignIO`,
    `Bio.Phylo` tree inspection)
==============================================================================
"""

from __future__ import annotations

from pathlib import Path
import numpy as np
import pandas as pd
from Bio import AlignIO, Phylo


def main() -> None:
    base_dir = Path(__file__).resolve().parents[2]
    input_dir = base_dir / "results" / "tables"
    aln_dir = base_dir / "results" / "alignments"
    tree_dir = base_dir / "results" / "trees"
    res_dir = base_dir / "results" / "tables"

    meta_df = pd.read_csv(input_dir / "sequence_metadata_for_day5_tree.csv")
    ref_df = pd.read_csv(input_dir / "selected_reference_sequences_table.csv")
    func_df = pd.read_csv(input_dir / "protein_function_and_conserved_domains.csv")
    rep_df = pd.read_csv(input_dir / "representative_sequences_table.csv")
    cnt_df = pd.read_csv(input_dir / "outlet_by_cluster_counts.csv")
    prop_df = pd.read_csv(input_dir / "outlet_by_cluster_proportions.csv")
    c_sum_df = pd.read_csv(input_dir / "cluster_summary_stats.csv")
    clade_df = pd.read_csv(res_dir / "clade_bootstrap_support_summary.csv")

    aln_untrim = AlignIO.read(str(aln_dir / "rpob_26_untrimmed_clustalo.fasta"), "fasta")
    aln_auto = AlignIO.read(str(aln_dir / "rpob_26_trimmed_automated1.fasta"), "fasta")
    ml_tree = Phylo.read(str(tree_dir / "ml_best_LG_G4_I_F_automated1_rooted_bs500.nwk"), "newick")

    seq_untrim = {r.id: np.array(list(str(r.seq)), dtype="U1") for r in aln_untrim}
    seq_auto = {r.id: np.array(list(str(r.seq)), dtype="U1") for r in aln_auto}

    # 1. Exact Representative-to-Reference Pairwise AA Differences & ML Patristic Distances (20 rows)
    pw_rows = []
    for _, rrow in ref_df.iterrows():
        cid = int(rrow["cluster_id"])
        rep_id = str(rrow["representative_id"])
        ref_tip = str(rrow["clean_tip_id"])

        u_rep, u_ref = seq_untrim[rep_id], seq_untrim[ref_tip]
        both_u = (u_rep != "-") & (u_ref != "-")
        shared_u = int(np.sum(both_u))
        diff_u = int(np.sum(u_rep[both_u] != u_ref[both_u]))
        gap_cols_u = int(np.sum((u_rep == "-") ^ (u_ref == "-")))
        ident_u = round(100.0 * (shared_u - diff_u) / shared_u, 2)

        a_rep, a_ref = seq_auto[rep_id], seq_auto[ref_tip]
        both_a = (a_rep != "-") & (a_ref != "-")
        shared_a = int(np.sum(both_a))
        diff_a = int(np.sum(a_rep[both_a] != a_ref[both_a]))
        ident_a = round(100.0 * (shared_a - diff_a) / shared_a, 2)

        patristic_ml = round(float(ml_tree.distance(rep_id, ref_tip)), 6)

        pw_rows.append({
            "cluster_id": cid,
            "representative_id": rep_id,
            "reference_slot": int(rrow["ref_slot"]),
            "reference_tier": rrow["taxonomic_tier"],
            "reference_tip_id": ref_tip,
            "reference_accession": rrow["accession"],
            "reference_species": rrow["scientific_name"],
            "reference_genus": rrow["genus"],
            "reference_family": rrow["family"],
            "blastp_percent_identity": float(rrow["percent_identity"]),
            "blastp_percent_positives": float(rrow["percent_positives_similarity"]),
            "untrimmed_shared_aa": shared_u,
            "untrimmed_aa_substitutions": diff_u,
            "untrimmed_indel_columns": gap_cols_u,
            "untrimmed_pairwise_identity_pct": ident_u,
            "automated1_shared_aa": shared_a,
            "automated1_aa_substitutions": diff_a,
            "automated1_pairwise_identity_pct": ident_a,
            "ml_patristic_distance_subs_per_site": patristic_ml,
        })

    pw_df = pd.DataFrame(pw_rows)
    pw_df.to_csv(res_dir / "representative_to_reference_aa_differences.csv", index=False)
    pw_df.to_csv(res_dir / "representative_to_reference_aa_differences.tsv", sep="\t", index=False)

    # Helper to look up clade bootstrap support by cluster & rank
    def get_clade_bs(cid: int, rank_prefix: str) -> tuple[str, float, float, float]:
        c_tag = f"C{cid}"
        sub = clade_df[
            (clade_df["cluster_scope"] == c_tag)
            & (clade_df["taxonomic_rank_or_scope"].str.startswith(rank_prefix))
        ]
        if sub.empty:
            return ("Not monophyletic / N/A", np.nan, np.nan, np.nan)
        r0 = sub.iloc[0]
        return (
            str(r0["clade_name"]),
            float(r0["ml_auto1_bs500_pct"]),
            float(r0["ml_untrimmed_bs200_pct"]),
            float(r0["nj_blosum62_bs1000_pct"]),
        )

    # Build outlet summary string per cluster from Day 2 tables
    cnt_outlets = cnt_df[cnt_df["outlet_id"] != "Total"].copy()
    prop_merged = pd.merge(cnt_outlets, prop_df, on=["outlet_id", "total_sequences"], how="inner")

    def format_outlet_footprint(cid: int) -> tuple[int, int, str]:
        col_c = f"Cluster_{cid}"
        col_p = f"Cluster_{cid}_pct"
        present = prop_merged[prop_merged[col_c] > 0]
        n_out = len(present)
        tot_seq = int(present[col_c].sum())
        parts = [f"{r['outlet_id']}: {int(r[col_c])}/{int(r['total_sequences'])} ({r[col_p]:.1f}%)" for _, r in present.iterrows()]
        return n_out, tot_seq, "; ".join(parts)

    # Curated biological/taxonomic judgement & uncertainty synthesis per sequence group (Clusters 1-5)
    taxonomic_notes = {
        1: {
            "lowest_confident_rank": "Genus / Species-level affinity (Brachybacterium, cf. B. alimentarium)",
            "confident_taxon_assignment": "Brachybacterium (closest match Brachybacterium alimentarium)",
            "provisional_species_match": "Brachybacterium alimentarium (WP_114328543.1)",
            "epidemiological_role": "Widespread food-surface / dairy-fermentation commensal (non-implicated background flora)",
            "key_uncertainties": (
                "1) Only 1 aa substitution separates seq074_outlet_05 from B. alimentarium (99.91% identity), while a "
                "MULTISPECIES Brachybacterium RefSeq record (WP_096163301.1) is 100% identical across unsampled close congeners; "
                "2) 7 of 22 Cluster 1 DNA isolates are 5'/3' truncated, though all 15 full-length isolates encode identical RpoB proteins."
            ),
        },
        2: {
            "lowest_confident_rank": "Genus / Species-group affinity (Micrococcus, cf. M. luteus group)",
            "confident_taxon_assignment": "Micrococcus (100% RpoB match to Micrococcus luteus)",
            "provisional_species_match": "Micrococcus luteus (WP_012751038.1)",
            "epidemiological_role": "Ubiquitous skin, air, and meat-handling environmental commensal (7/8 outlets; background flora)",
            "key_uncertainties": (
                "1) Although seq033_outlet_05 shares 100.00% RpoB identity (0 aa differences) with M. luteus and clusters strongly "
                "apart from M. endophyticus (28 aa diffs) and M. flavus (45 aa diffs), close M. luteus-group siblings (e.g. M. aloeverae / M. yunnanensis) "
                "were not all sampled in the 4-reference design; 2) Single-locus identity cannot distinguish strain sources across the 7 outlets."
            ),
        },
        3: {
            "lowest_confident_rank": "Species-group within Bifidobacterium (B. longum / B. breve clade; Family Bifidobacteriaceae)",
            "confident_taxon_assignment": "Bifidobacterium longum group (Bifidobacteriaceae)",
            "provisional_species_match": "Bifidobacterium longum (WP_013582405.1)",
            "epidemiological_role": "Common gut / probiotic commensal across 6/8 outlets (non-enterotoxigenic background/handling indicator)",
            "key_uncertainties": (
                "1) seq053_outlet_02 is 100.00% identical (0 aa diffs) to B. longum and differs by only 6 aa (99.49%) from sister species B. breve, "
                "and B. longum comprises multiple subspecies (longum, infantis, suis); 2) In Bifidobacteriaceae, Gardnerella vaginalis nests sister to "
                "B. adolescentis, making nominal Bifidobacterium paraphyletic unless taxonomic reclassification (GTDB/Nouioui et al. 2018) is accounted for."
            ),
        },
        4: {
            "lowest_confident_rank": "Species-complex within Lactiplantibacillus (L. plantarum group)",
            "confident_taxon_assignment": "Lactiplantibacillus plantarum complex (Lactobacillaceae)",
            "provisional_species_match": "Lactiplantibacillus plantarum (WP_058011659.1)",
            "epidemiological_role": "Ubiquitous meat-curing and fermentation lactic acid bacterium present in all 8/8 outlets (benign commensal)",
            "key_uncertainties": (
                "1) seq092_outlet_08 differs by only 1 conservative aa substitution from L. plantarum (99.92% id; 100% BLOSUM62 positives) and 14 aa from "
                "L. pentosus, while WP_003641246.1 is a 100%-identical MULTISPECIES record shared across L. plantarum/paraplantarum/argentoratensis; "
                "2) Terminal sister-pair bootstrap between seq092_outlet_08 and L. plantarum is moderate because a single variable site splits them."
            ),
        },
        5: {
            "lowest_confident_rank": "Species-complex within Staphylococcus (Staphylococcus aureus complex)",
            "confident_taxon_assignment": "Staphylococcus aureus complex (closest match S. aureus; distinct from coagulase-negative S. epidermidis)",
            "provisional_species_match": "Staphylococcus aureus (WP_327759653.1)",
            "epidemiological_role": "PRIMARY CANDIDATE FOODBORNE PATHOGEN — Exclusively restricted to outlet_01 (9/15, 60.0%) and outlet_02 (8/15, 53.3%)",
            "key_uncertainties": (
                "1) Species-complex boundary: seq068_outlet_01 differs by 1 aa from S. aureus WP_327759653.1 (99.92%) and only 3 aa from sister species "
                "S. argenteus WP_031787941.1 (99.75%, also enterotoxigenic), yielding 100% bootstrap for the {seq068 + S. aureus + S. argenteus} complex "
                "but moderate bootstrap on the 1-aa internal split; 2) Functional & epidemiological boundary: rpoB alone cannot prove staphylococcal "
                "enterotoxin gene carriage/expression (sea-see), bacterial load, or WGS clonal identity with clinical patient isolates."
            ),
        },
    }

    group_rows = []
    for cid in range(1, 6):
        rep_sub = rep_df[rep_df["cluster_id"] == cid].iloc[0]
        c_sub = c_sum_df[c_sum_df["cluster_id"] == cid].iloc[0]
        f_sub = func_df[func_df["cluster_id"] == cid].iloc[0]
        pw_sub = pw_df[pw_df["cluster_id"] == cid].sort_values("untrimmed_aa_substitutions")

        nearest_pw = pw_sub.iloc[0]
        second_pw = pw_sub.iloc[1]
        n_out, tot_seq, out_detail = format_outlet_footprint(cid)

        _, fam_ml, fam_untr, fam_nj = get_clade_bs(cid, "Family")
        _, gen_ml, gen_untr, gen_nj = get_clade_bs(cid, "Genus")
        _, cpx_ml, cpx_untr, cpx_nj = get_clade_bs(cid, "Species Complex")
        _, sis_ml, sis_untr, sis_nj = get_clade_bs(cid, "Species Sister Pair")

        notes = taxonomic_notes[cid]
        group_rows.append({
            "cluster_id": cid,
            "cluster_label": f"Cluster {cid}",
            "n_total_dna_sequences": tot_seq,
            "n_full_length_identical_aa": int(rep_sub["n_eligible_full_length"]),
            "n_outlets_detected": f"{n_out}/8",
            "outlet_distribution_detail": out_detail,
            "representative_id": str(rep_sub["representative_id"]),
            "protein_length_aa": int(f_sub["protein_length_aa"]),
            "dna_gc_pct": float(rep_sub["gc_content_pct"]),
            "phylum": str(f_sub["candidate_phylum"]),
            "family": str(f_sub["candidate_family"]),
            "family_clade_bootstrap_ml_nj_pct": f"ML={fam_ml:.1f}% (Untrim={fam_untr:.1f}%) | NJ={fam_nj:.1f}%",
            "genus_clade_bootstrap_ml_nj_pct": (
                f"ML={gen_ml:.1f}% (Untrim={gen_untr:.1f}%) | NJ={gen_nj:.1f}%"
                if not np.isnan(gen_ml)
                else "Paraphyletic nominal genus (Gardnerella nested in Bifidobacteriaceae; Family ML=100.0%)"
            ),
            "species_complex_bootstrap_ml_nj_pct": f"ML={cpx_ml:.1f}% | NJ={cpx_nj:.1f}%",
            "focal_sister_pair_bootstrap_ml_nj_pct": f"ML={sis_ml:.1f}% | NJ={sis_nj:.1f}%",
            "nearest_ref_species_and_accession": f"{nearest_pw['reference_species']} ({nearest_pw['reference_accession']})",
            "nearest_ref_aa_diffs_and_identity": (
                f"{int(nearest_pw['untrimmed_aa_substitutions'])}/{int(nearest_pw['untrimmed_shared_aa'])} aa diffs "
                f"({nearest_pw['untrimmed_pairwise_identity_pct']:.2f}% id; Auto1={int(nearest_pw['automated1_aa_substitutions'])} diffs)"
            ),
            "second_closest_ref_and_aa_diffs": (
                f"{second_pw['reference_species']} ({int(second_pw['untrimmed_aa_substitutions'])} aa diffs, "
                f"{second_pw['untrimmed_pairwise_identity_pct']:.2f}% id)"
            ),
            "lowest_confident_taxonomic_rank": notes["lowest_confident_rank"],
            "confident_taxon_assignment": notes["confident_taxon_assignment"],
            "provisional_species_match": notes["provisional_species_match"],
            "epidemiological_and_pathogen_assessment": notes["epidemiological_role"],
            "key_uncertainties_and_limitations": notes["key_uncertainties"],
        })

    group_df = pd.DataFrame(group_rows)
    group_df.to_csv(res_dir / "group_taxonomic_judgements_and_uncertainties.csv", index=False)
    group_df.to_csv(res_dir / "group_taxonomic_judgements_and_uncertainties.tsv", sep="\t", index=False)

    # 3. Structured Pipeline-Wide Uncertainty & Evidence Strength Matrix (7 dimensions)
    unc_rows = [
        {
            "dimension_id": "U1_Gene_vs_Species_Tree",
            "uncertainty_category": "Single-Locus Gene Tree vs Whole-Genome Species Tree (Week 3 Slides 31-32 & Recap Slide 7)",
            "affected_scope": "All 5 Sequence Groups",
            "empirical_observation": "Phylogeny is inferred from a single ~1,162-1,204 aa core housekeeping protein (RpoB) rather than core-genome MLST/WGS.",
            "impact_on_conclusions": "High confidence at Phylum/Family/Genus/Species-complex levels (100% bootstrap), because rpoB is essential, single-copy, and conserved; however, rare horizontal gene transfer, intragenic recombination, or incomplete lineage sorting cannot be excluded from one locus alone.",
            "mitigation_in_pipeline": "Cross-validated BLASTP, CD-Search conserved domains, NJ distance trees, and rate-heterogeneous +F ML trees across 3 trimming regimes.",
        },
        {
            "dimension_id": "U2_Species_Complex_Resolution",
            "uncertainty_category": "Shallow Divergence Within Bacterial Species Complexes",
            "affected_scope": "Cluster 5 (S. aureus vs S. argenteus), Cluster 4 (L. plantarum complex), Cluster 3 (B. longum/breve), Cluster 1 (Brachybacterium)",
            "empirical_observation": "Within Cluster 5, seq068_outlet_01 differs by 1 aa from S. aureus WP_327759653.1 and 3 aa from S. argenteus WP_031787941.1; MULTISPECIES 100%-identical RefSeq entries exist for C1, C4, and C5.",
            "impact_on_conclusions": "The S. aureus species complex (excluding coagulase-negative S. epidermidis, 34 aa diffs) is 100% bootstrap-supported, whereas distinguishing S. aureus sensu stricto from S. argenteus rests on 1-2 informative amino acid sites.",
            "mitigation_in_pipeline": "Explicitly included close sister species (Tier 2 references) via organism-filtered BLASTP searches and distinguished confident species-complex rank from provisional species match.",
        },
        {
            "dimension_id": "U3_Bifidobacteriaceae_Nomenclature",
            "uncertainty_category": "Non-Monophyly of Nominal Genus Bifidobacterium Relative to Gardnerella",
            "affected_scope": "Cluster 3 (Bifidobacteriaceae clade)",
            "empirical_observation": "Gardnerella vaginalis branches sister to Bifidobacterium adolescentis inside the 100%-supported Bifidobacteriaceae clade while {seq053_outlet_02 + B. longum + B. breve} forms a 100%-supported sister subclade.",
            "impact_on_conclusions": "Reflects historical clinical naming of Gardnerella within evolutionary Bifidobacterium (documented in GTDB & Nouioui et al., 2018) rather than tree estimation error; does not affect seq053_outlet_02 placement in the B. longum group.",
            "mitigation_in_pipeline": "Included Tier 4 family-level reference G. vaginalis, revealing this real taxonomic boundary and reporting both subclade and family support.",
        },
        {
            "dimension_id": "U4_Within_Cluster_Sequence_Truncation",
            "uncertainty_category": "Single Representative Per Cluster & 23 Terminally Truncated DNA Isolates",
            "affected_scope": "All 100 DNA Isolates Across Clusters 1-5",
            "empirical_observation": "77/100 DNA sequences are full-length and encode 100% identical RpoB amino acid sequences within each cluster, whereas 23/100 sequences carry 5'/3' terminal truncations and silent SNPs.",
            "impact_on_conclusions": "Medoid full-length representatives capture 100% of full-length protein diversity, while DNA-level synonymous SNPs within clusters (mean raw p ~0.04) indicate multiple strains or sequencing error not visible at the single representative protein tip.",
            "mitigation_in_pipeline": "Verified in Day 2 & Day 3 that all 23 truncated sequences cluster unambiguously (silhouette >= 0.693) with their respective full-length cluster medoids.",
        },
        {
            "dimension_id": "U5_Alignment_Indels_and_Compositional_Bias",
            "uncertainty_category": "Lineage-Specific Indels (E. coli SI3 & Bacillota Insertions) and Genomic GC Bias (38.9%-66.9%)",
            "affected_scope": "26-Taxon Cross-Phylum Alignment & Deep Branch Lengths",
            "empirical_observation": "Untrimmed MSA contains 24.05% gaps due to outgroup SI3 and phylum-specific loops; extreme DNA GC variation shifts empirical amino acid frequencies (+F improves AIC by >105 units; +G4+I improves AIC by >1,290 units).",
            "impact_on_conclusions": "Topology of all 5 family clades and major phyla is 100% invariant across Untrimmed (1,563 aa), TrimAl -automated1 (1,169 aa), Strict NoGaps (1,038 aa), NJ, ML, and alternative outgroups (P. aeruginosa, B. fragilis).",
            "mitigation_in_pipeline": "Applied TrimAl -automated1, compared 12 substitution models via AIC (selecting LG+G4+I+F), and verified outgroup & trimming sensitivity.",
        },
        {
            "dimension_id": "U6_Virulence_and_Enterotoxin_Gap",
            "uncertainty_category": "Absence of Direct Virulence / Enterotoxin Gene & Expression Evidence",
            "affected_scope": "Cluster 5 Pathogenicity Interpretation",
            "empirical_observation": "Staphylococcal food poisoning is caused by heat-stable enterotoxins (SEA-SEE / SEl) encoded on accessory mobile elements (prophages, pathogenicity islands), which are not assayed by rpoB sequencing.",
            "impact_on_conclusions": "Detection of S. aureus complex in meat strongly identifies a plausible causative hazard, but cannot prove that the sampled isolates carry or expressed enterotoxin genes in the food product.",
            "mitigation_in_pipeline": "Framed Cluster 5 as the primary candidate pathogen requiring toxin gene PCR/immunoassay and WGS confirmation.",
        },
        {
            "dimension_id": "U7_Epidemiological_Causation_and_Sampling",
            "uncertainty_category": "Lack of Patient Clinical Isolates, Bacterial Load Data, and Shared Supply-Chain Metadata",
            "affected_scope": "Implication of outlet_01 and outlet_02",
            "empirical_observation": "Cluster 5 occurs exclusively in outlet_01 (9/15) and outlet_02 (8/15) and in 0/70 samples from outlets 03-08, yet sample sizes per outlet are modest (n=8-15) and no victim clinical isolates or meat supplier records are provided.",
            "impact_on_conclusions": "Strongly implicates outlet_01 and outlet_02 (or a shared meat supplier/handler linking both outlets) as priority investigation targets, without proving direct transmission to patients or distinguishing primary supplier contamination from cross-contamination.",
            "mitigation_in_pipeline": "Combined outlet x cluster contingency proportions with phylogenetic evidence and stated explicit UKHSA follow-up recommendations.",
        },
    ]
    unc_df = pd.DataFrame(unc_rows)
    unc_df.to_csv(res_dir / "uncertainty_matrix_across_pipeline.csv", index=False)
    unc_df.to_csv(res_dir / "uncertainty_matrix_across_pipeline.tsv", sep="\t", index=False)

    print("[03_synthesize_taxonomic_judgements] Exported pairwise AA diffs, 5-group taxonomic judgements, and 7-dimension uncertainty matrix.")


if __name__ == "__main__":
    main()
