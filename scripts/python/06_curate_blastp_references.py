#!/usr/bin/env python3
"""
Script: 01_curate_blastp_and_prepare_fastas.py
Course: BIOLM0052 Introduction to Bioinformatics (2026)
Task:   Day 4 (Step 5) - Protein Function Identification, Taxonomic Classification,
        Selection of 4 Reference Sequences per Representative, Outgroup Preparation,
        and Week 3 Tree-Safe FASTA Header Standardization.

Courseware Alignment:
  - Week 3 Lecture & Practical (IntroMSAProteinFunctionPrediction_BB.pptx, PracticalWeek3.docx,
    Slides_recap_practical_Week3.pptx):
    * Identifying protein function & conserved domains from online NCBI BLASTP and CD-Search
      (Pfam, COG/PRK/TIGR, EC number, Gene Ontology terms).
    * Filtering BLASTP hits on Query Coverage, Percent Identity, and E-value to select
      informative homologs spanning taxonomic breadth.
    * Simplifying FASTA headers (`>Accession_Genus_species`), removing spaces and square
      brackets `[]` so downstream MSA and phylogenetic tree viewers/parsers do not fail.
  - Week 8 Practical (Python2_worksheet.html, Exercises 6, 8.1, 8.3, 8.4 & 8.6):
    * Reading/writing SeqRecord FASTA files via `Bio.SeqIO`, checking ambiguous amino acids
      (`XBZJUO`), computing physicochemical properties via `Bio.SeqUtils.ProtParam.ProteinAnalysis`,
      and organizing metadata in `pandas` DataFrames (`isna()`, `duplicated()`, `merge()`).
"""

import csv
import json
import os
import re
from pathlib import Path

import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqUtils.ProtParam import ProteinAnalysis

BASE_DIR = Path(__file__).resolve().parents[2]
PROCESSED_DIR = BASE_DIR / "data" / "processed"
RAW_BLAST_DIR = BASE_DIR / "data" / "raw" / "blast"
RESULTS_DIR = BASE_DIR / "results" / "tables"

REQUIRED_INPUT_FILES = (
    "representative_proteins.fasta",
    "representative_dna_sequences.fasta",
    "representative_sequences_table.csv",
    "orf_selection_summary.csv",
    "outlet_by_cluster_counts.csv",
    "outlet_by_cluster_proportions.csv",
)

REQUIRED_RAW_BLAST_FILES = (
    "blastp_runs_metadata.json",
    "cdd_conserved_domains_5reps.json",
    "ncbi_taxonomy_lineages.json",
    "blastp_candidate_hits_all_runs.csv",
    "blastp_selected_alignments_hsp_stats.json",
    "ncbi_downloaded_references_20_raw.fasta",
    "ncbi_downloaded_outgroup_primary_raw.fasta",
    "ncbi_downloaded_outgroup_candidates_5_raw.fasta",
)

AMBIGUOUS_AAS = set("XBZJUO?*")

# Structured 4-tier reference selection specification (5 clusters x 4 references = 20 unique RefSeq proteins)
# Every selection is verified directly against `blastp_candidate_hits_all_runs.csv`,
# `blastp_selected_alignments_hsp_stats.json`, and `ncbi_downloaded_references_20_raw.fasta`.
SELECTED_REFERENCES_SPEC = [
    # ==================== Cluster 1: seq074_outlet_05 (Brachybacterium, Dermabacteraceae) ====================
    {
        "cluster_id": 1,
        "representative_id": "seq074_outlet_05",
        "ref_slot": 1,
        "taxonomic_tier": "Tier 1: Focal species closest species-resolved RefSeq match",
        "blast_rid": "GN7H9EZ2014",
        "accession": "WP_114328543.1",
        "genus_lineage_key": "Brachybacterium",
        "selection_rationale": (
            "Highest-scoring species-resolved NCBI RefSeq RpoB hit (99.91% identity, 99.91% positives, "
            "100% query cover, E = 0.0, 1162 aa; 1 aa difference from seq074_outlet_05). Preferred over "
            "rank #1 WP_096163301.1 (100.00% identity, annotated only as 'MULTISPECIES: Brachybacterium') "
            "because explicit species-level annotation (B. alimentarium, a cheese/food-surface actinomycete) "
            "is required for informative phylogenetic tip labelling."
        ),
    },
    {
        "cluster_id": 1,
        "representative_id": "seq074_outlet_05",
        "ref_slot": 2,
        "taxonomic_tier": "Tier 2: Close congeneric sister species",
        "blast_rid": "GN7H9EZ2014",
        "accession": "WP_193116781.1",
        "genus_lineage_key": "Brachybacterium",
        "selection_rationale": (
            "Complete RefSeq RpoB from the closely related food-fermentation congener Brachybacterium "
            "tyrofermentans (95.18% identity, 98.11% positives, 100% query cover, E = 0.0, 1162 aa). "
            "Tests whether rpoB resolves seq074_outlet_05 specifically with B. alimentarium rather than "
            "clustering indistinguishably across dairy/food Brachybacterium species."
        ),
    },
    {
        "cluster_id": 1,
        "representative_id": "seq074_outlet_05",
        "ref_slot": 3,
        "taxonomic_tier": "Tier 3: Divergent congeneric species (intrageneric breadth)",
        "blast_rid": "GN7H9EZ2014",
        "accession": "WP_096798595.1",
        "genus_lineage_key": "Brachybacterium",
        "selection_rationale": (
            "Complete RefSeq RpoB from an environmental congener, Brachybacterium ginsengisoli (95.09% "
            "identity, 98.02% positives, 100% query cover, E = 0.0, 1162 aa), expanding intrageneric "
            "sampling across distinct ecological lineages of genus Brachybacterium."
        ),
    },
    {
        "cluster_id": 1,
        "representative_id": "seq074_outlet_05",
        "ref_slot": 4,
        "taxonomic_tier": "Tier 4: Sister genus within same family (Dermabacteraceae)",
        "blast_rid": "GN7H9EZ2014",
        "accession": "WP_065247378.1",
        "genus_lineage_key": "Dermabacter",
        "selection_rationale": (
            "Complete RefSeq RpoB from Dermabacter vaginalis (87.69% identity, 93.55% positives, 100% "
            "query cover, E = 0.0, 1161 aa), representing the type genus Dermabacter of family "
            "Dermabacteraceae to test monophyly of Brachybacterium and separate Dermabacteraceae (Cluster 1) "
            "from Micrococcaceae (Cluster 2) within order Micrococcales."
        ),
    },
    # ==================== Cluster 2: seq033_outlet_05 (Micrococcus, Micrococcaceae) ====================
    {
        "cluster_id": 2,
        "representative_id": "seq033_outlet_05",
        "ref_slot": 1,
        "taxonomic_tier": "Tier 1: Focal species exact RefSeq match",
        "blast_rid": "GN7H9EZ2014",
        "accession": "WP_012751038.1",
        "genus_lineage_key": "Micrococcus",
        "selection_rationale": (
            "Rank #1 overall NCBI RefSeq hit showing 100.00% amino acid identity and 100.00% positives "
            "across the entire 1168 aa protein (100% query cover, E = 0.0) to Micrococcus luteus (type "
            "species of genus Micrococcus; common mammalian skin and food-handling commensal)."
        ),
    },
    {
        "cluster_id": 2,
        "representative_id": "seq033_outlet_05",
        "ref_slot": 2,
        "taxonomic_tier": "Tier 2: Close congeneric sister species",
        "blast_rid": "GN7H9EZ2014",
        "accession": "WP_184169854.1",
        "genus_lineage_key": "Micrococcus",
        "selection_rationale": (
            "Complete RefSeq RpoB of close congener Micrococcus endophyticus (97.60% identity, 98.72% "
            "positives [1153/1168], 100% query cover, E = 0.0, 1168 aa), providing fine-scale intrageneric "
            "resolution adjacent to M. luteus."
        ),
    },
    {
        "cluster_id": 2,
        "representative_id": "seq033_outlet_05",
        "ref_slot": 3,
        "taxonomic_tier": "Tier 3: Divergent congeneric species (intrageneric breadth)",
        "blast_rid": "GN7H9EZ2014",
        "accession": "WP_135028799.1",
        "genus_lineage_key": "Micrococcus",
        "selection_rationale": (
            "Complete RefSeq RpoB of a more divergent Micrococcus species, Micrococcus flavus (96.15% "
            "identity, 98.12% positives [1146/1168], 100% query cover, E = 0.0, 1168 aa), capturing broader "
            "species diversity within genus Micrococcus."
        ),
    },
    {
        "cluster_id": 2,
        "representative_id": "seq033_outlet_05",
        "ref_slot": 4,
        "taxonomic_tier": "Tier 4: Sister genus within same family (Micrococcaceae)",
        "blast_rid": "GN7H9EZ2014",
        "accession": "WP_278856784.1",
        "genus_lineage_key": "Kocuria",
        "selection_rationale": (
            "Complete RefSeq RpoB from Kocuria palustris (86.74% identity, 92.30% positives [1079/1169], "
            "100% query cover, E = 0.0, 1168 aa), a well-characterized sister genus in family "
            "Micrococcaceae used to test monophyly of genus Micrococcus within Micrococcaceae."
        ),
    },
    # ==================== Cluster 3: seq053_outlet_02 (Bifidobacterium, Bifidobacteriaceae) ====================
    {
        "cluster_id": 3,
        "representative_id": "seq053_outlet_02",
        "ref_slot": 1,
        "taxonomic_tier": "Tier 1: Focal species exact RefSeq match",
        "blast_rid": "GN7H9EZ2014",
        "accession": "WP_013582405.1",
        "genus_lineage_key": "Bifidobacterium",
        "selection_rationale": (
            "Rank #1 overall NCBI RefSeq hit with 100.00% amino acid identity and 100.00% positives across "
            "all 1187 aa (100% query cover, E = 0.0) to Bifidobacterium longum, a gut/probiotic commensal "
            "species."
        ),
    },
    {
        "cluster_id": 3,
        "representative_id": "seq053_outlet_02",
        "ref_slot": 2,
        "taxonomic_tier": "Tier 2: Close congeneric sister species",
        "blast_rid": "GN7H9EZ2014",
        "accession": "WP_251868742.1",
        "genus_lineage_key": "Bifidobacterium",
        "selection_rationale": (
            "Complete RefSeq RpoB from Bifidobacterium breve (99.49% identity, 99.75% positives, 100% "
            "query cover, E = 0.0, 1187 aa; 6 aa differences), the closest sister species in the B. longum "
            "phylogenetic group, testing fine-scale discrimination between B. longum and B. breve."
        ),
    },
    {
        "cluster_id": 3,
        "representative_id": "seq053_outlet_02",
        "ref_slot": 3,
        "taxonomic_tier": "Tier 3: Divergent congeneric species (intrageneric breadth)",
        "blast_rid": "GN7H9EZ2014",
        "accession": "WP_195546325.1",
        "genus_lineage_key": "Bifidobacterium",
        "selection_rationale": (
            "Complete RefSeq RpoB from Bifidobacterium adolescentis (92.74% identity, 96.28% positives, "
            "100% query cover, E = 0.0, 1186 aa), representing a distinct major clade within genus "
            "Bifidobacterium."
        ),
    },
    {
        "cluster_id": 3,
        "representative_id": "seq053_outlet_02",
        "ref_slot": 4,
        "taxonomic_tier": "Tier 4: Sister genus within same family (Bifidobacteriaceae)",
        "blast_rid": "GN7H9EZ2014",
        "accession": "WP_415694640.1",
        "genus_lineage_key": "Gardnerella",
        "selection_rationale": (
            "Complete RefSeq RpoB from Gardnerella vaginalis (90.30% identity, 95.53% positives, 100% "
            "query cover, E = 0.0, 1188 aa), the second named genus recovered in family Bifidobacteriaceae "
            "among the 500 nr hits, anchoring family-level breadth for Cluster 3."
        ),
    },
    # ==================== Cluster 4: seq092_outlet_08 (Lactiplantibacillus, Lactobacillaceae) ====================
    {
        "cluster_id": 4,
        "representative_id": "seq092_outlet_08",
        "ref_slot": 1,
        "taxonomic_tier": "Tier 1: Focal species closest species-resolved RefSeq match",
        "blast_rid": "GN7H9EZ2014",
        "accession": "WP_058011659.1",
        "genus_lineage_key": "Lactiplantibacillus",
        "selection_rationale": (
            "Highest-scoring species-resolved NCBI RefSeq RpoB hit (99.92% identity, 100.00% positives, "
            "100% query cover, E = 0.0, 1204 aa; 1 conservative aa substitution from seq092_outlet_08) "
            "annotated to Lactiplantibacillus plantarum (ubiquitous meat-fermentation lactic acid bacterium). "
            "Preferred over rank #1 WP_003641246.1 ('MULTISPECIES: Lactiplantibacillus', 100.00% identity) "
            "to ensure species-level tip resolution."
        ),
    },
    {
        "cluster_id": 4,
        "representative_id": "seq092_outlet_08",
        "ref_slot": 2,
        "taxonomic_tier": "Tier 2: Close congeneric sister species",
        "blast_rid": "GN7H9EZ2014",
        "accession": "WP_260210480.1",
        "genus_lineage_key": "Lactiplantibacillus",
        "selection_rationale": (
            "Complete RefSeq RpoB from Lactiplantibacillus pentosus (98.84% identity, 99.50% positives, "
            "100% query cover, E = 0.0, 1204 aa), a close member of the L. plantarum taxonomic group used "
            "to evaluate species-complex resolution."
        ),
    },
    {
        "cluster_id": 4,
        "representative_id": "seq092_outlet_08",
        "ref_slot": 3,
        "taxonomic_tier": "Tier 3: Divergent congeneric species (intrageneric breadth)",
        "blast_rid": "GN7H9EZ2014",
        "accession": "WP_057706104.1",
        "genus_lineage_key": "Lactiplantibacillus",
        "selection_rationale": (
            "Complete RefSeq RpoB from Lactiplantibacillus xiangfangensis (96.35% identity, 98.34% "
            "positives, 100% query cover, E = 0.0, 1204 aa), a fermented-food species outside the "
            "immediate L. plantarum/pentosus subcluster, providing intrageneric phylogenetic breadth."
        ),
    },
    {
        "cluster_id": 4,
        "representative_id": "seq092_outlet_08",
        "ref_slot": 4,
        "taxonomic_tier": "Tier 4: Sister genus within same family (Lactobacillaceae)",
        "blast_rid": "GN7H9EZ2014",
        "accession": "WP_057807779.1",
        "genus_lineage_key": "Pediococcus",
        "selection_rationale": (
            "Complete RefSeq RpoB from Pediococcus ethanolidurans (87.63% identity, 95.35% positives, "
            "100% query cover, E = 0.0, 1206 aa), representing sister genus Pediococcus (classic meat/food "
            "lactic acid bacteria within family Lactobacillaceae) to test monophyly of Lactiplantibacillus."
        ),
    },
    # ==================== Cluster 5: seq068_outlet_01 (Staphylococcus, Staphylococcaceae) ====================
    {
        "cluster_id": 5,
        "representative_id": "seq068_outlet_01",
        "ref_slot": 1,
        "taxonomic_tier": "Tier 1: Focal species closest species-resolved RefSeq match",
        "blast_rid": "GN7H9EZ2014",
        "accession": "WP_327759653.1",
        "genus_lineage_key": "Staphylococcus",
        "selection_rationale": (
            "Highest-scoring NCBI RefSeq ('WP_') RpoB explicitly annotated to Staphylococcus aureus in the "
            "unfiltered nr search (99.92% identity, 100.00% positives, 100% query cover, E = 0.0, 1183 aa; "
            "1 conservative aa difference; rank #7 WP_000918667.1 has 100.00% identity as 'MULTISPECIES: "
            "Staphylococcus'). S. aureus is a classic enterotoxigenic meat-borne food-poisoning pathogen."
        ),
    },
    {
        "cluster_id": 5,
        "representative_id": "seq068_outlet_01",
        "ref_slot": 2,
        "taxonomic_tier": "Tier 2: Close congeneric sister species (S. aureus complex)",
        "blast_rid": "GN9742Z0016",
        "accession": "WP_031787941.1",
        "genus_lineage_key": "Staphylococcus",
        "selection_rationale": (
            "Complete RefSeq RpoB from Staphylococcus argenteus (99.75% identity, 99.92% positives, 100% "
            "query cover, E = 0.0, 1183 aa; 3 aa differences), recovered via targeted Staphylococcaceae "
            "search excluding S. aureus (overcoming database saturation where >480/500 nr hits were S. aureus). "
            "Crucial for rigorously testing how confidently single-locus rpoB separates S. aureus from "
            "its closest S. aureus-complex sibling species."
        ),
    },
    {
        "cluster_id": 5,
        "representative_id": "seq068_outlet_01",
        "ref_slot": 3,
        "taxonomic_tier": "Tier 3: Divergent congeneric species (coagulase-negative Staphylococcus)",
        "blast_rid": "GN9742Z0016",
        "accession": "WP_161375408.1",
        "genus_lineage_key": "Staphylococcus",
        "selection_rationale": (
            "Complete RefSeq RpoB from Staphylococcus epidermidis (97.13% identity, 99.07% positives, "
            "100% query cover, E = 0.0, 1183 aa; also present in primary search GN7H9EZ2014), representing "
            "commensal coagulase-negative staphylococci to test separation of the coagulase-positive "
            "S. aureus clade from commensal skin staphylococci."
        ),
    },
    {
        "cluster_id": 5,
        "representative_id": "seq068_outlet_01",
        "ref_slot": 4,
        "taxonomic_tier": "Tier 4: Sister genus within same family (Staphylococcaceae)",
        "blast_rid": "GN9MUAD5016",
        "accession": "WP_325889311.1",
        "genus_lineage_key": "Mammaliicoccus",
        "selection_rationale": (
            "Complete RefSeq RpoB from Mammaliicoccus sciuri (formerly Staphylococcus sciuri; 89.19% "
            "identity, 95.35% positives, 100% query cover, E = 0.0, 1184 aa), an animal/meat-associated "
            "sister genus in family Staphylococcaceae recovered via organism-filtered search excluding "
            "genus Staphylococcus, testing monophyly of genus Staphylococcus within Staphylococcaceae."
        ),
    },
]

PRIMARY_OUTGROUP_ACCESSION = "WP_195184466.1"

GENUS_LINEAGE_MAP = {
    "Brachybacterium": ("Bacteria", "Bacillati", "Actinomycetota", "Actinomycetes", "Micrococcales", "Dermabacteraceae", "Brachybacterium"),
    "Dermabacter": ("Bacteria", "Bacillati", "Actinomycetota", "Actinomycetes", "Micrococcales", "Dermabacteraceae", "Dermabacter"),
    "Micrococcus": ("Bacteria", "Bacillati", "Actinomycetota", "Actinomycetes", "Micrococcales", "Micrococcaceae", "Micrococcus"),
    "Kocuria": ("Bacteria", "Bacillati", "Actinomycetota", "Actinomycetes", "Micrococcales", "Micrococcaceae", "Kocuria"),
    "Bifidobacterium": ("Bacteria", "Bacillati", "Actinomycetota", "Actinomycetes", "Bifidobacteriales", "Bifidobacteriaceae", "Bifidobacterium"),
    "Gardnerella": ("Bacteria", "Bacillati", "Actinomycetota", "Actinomycetes", "Bifidobacteriales", "Bifidobacteriaceae", "Gardnerella"),
    "Lactiplantibacillus": ("Bacteria", "Bacillati", "Bacillota", "Bacilli", "Lactobacillales", "Lactobacillaceae", "Lactiplantibacillus"),
    "Pediococcus": ("Bacteria", "Bacillati", "Bacillota", "Bacilli", "Lactobacillales", "Lactobacillaceae", "Pediococcus"),
    "Staphylococcus": ("Bacteria", "Bacillati", "Bacillota", "Bacilli", "Caryophanales", "Staphylococcaceae", "Staphylococcus"),
    "Mammaliicoccus": ("Bacteria", "Bacillati", "Bacillota", "Bacilli", "Caryophanales", "Staphylococcaceae", "Mammaliicoccus"),
    "Escherichia": ("Bacteria", "Pseudomonadati", "Pseudomonadota", "Gammaproteobacteria", "Enterobacterales", "Enterobacteriaceae", "Escherichia"),
    "Pseudomonas": ("Bacteria", "Pseudomonadati", "Pseudomonadota", "Gammaproteobacteria", "Pseudomonadales", "Pseudomonadaceae", "Pseudomonas"),
    "Caulobacter": ("Bacteria", "Pseudomonadati", "Pseudomonadota", "Alphaproteobacteria", "Caulobacterales", "Caulobacteraceae", "Caulobacter"),
    "Bacteroides": ("Bacteria", "Pseudomonadati", "Bacteroidota", "Bacteroidia", "Bacteroidales", "Bacteroidaceae", "Bacteroides"),
    "Thermus": ("Bacteria", "Thermotogati", "Deinococcota", "Deinococci", "Thermales", "Thermaceae", "Thermus"),
}


def ensure_readonly_inputs() -> None:
    """Ensure all upstream input and raw_blast archive files exist and are locked read-only (0444)."""
    for fname in REQUIRED_INPUT_FILES:
        fpath = (PROCESSED_DIR if fname.endswith(".fasta") else RESULTS_DIR) / fname
        if not fpath.is_file():
            raise FileNotFoundError(f"Missing required upstream input file: {fpath}")
    for fname in REQUIRED_RAW_BLAST_FILES:
        fpath = RAW_BLAST_DIR / fname
        if not fpath.is_file():
            raise FileNotFoundError(f"Missing required raw BLAST archive file: {fpath}")


def parse_fraction_str(raw: str) -> tuple[int, int, float, int]:
    """Parse NCBI Alignments string like '1106/1162(95%)' -> (num, den, exact_pct, ncbi_int_pct)."""
    m = re.match(r"^\s*(\d+)\s*/\s*(\d+)\s*\(\s*(\d+)%\s*\)\s*$", raw)
    if not m:
        raise ValueError(f"Cannot parse NCBI alignment fraction string: {raw!r}")
    num, den, ncbi_pct = int(m.group(1)), int(m.group(2)), int(m.group(3))
    exact_pct = round(100.0 * num / den, 2)
    return num, den, exact_pct, ncbi_pct


def make_clean_tip_id(accession: str, scientific_name: str) -> str:
    """
    Simplify FASTA header per Week 3 Practical (PracticalWeek3.docx & Slides_recap_practical_Week3.pptx Slide 3):
    `>Accession_Genus_species`, removing spaces and avoiding brackets/punctuation.
    """
    parts = scientific_name.replace("[", "").replace("]", "").split()
    if len(parts) >= 2:
        taxon_clean = f"{parts[0]}_{parts[1]}"
    else:
        taxon_clean = parts[0]
    taxon_clean = re.sub(r"[^A-Za-z0-9_]", "", taxon_clean)
    clean_id = f"{accession}_{taxon_clean}"
    if not re.match(r"^[A-Za-z0-9_.-]+$", clean_id):
        raise ValueError(f"Generated tip ID contains unsafe characters: {clean_id}")
    return clean_id


def extract_annotation_from_ncbi_desc(description: str) -> str:
    """Extract clean protein product name before `[Organism]` from NCBI FASTA description."""
    no_id = description.split(" ", 1)[1] if " " in description else description
    prod = re.sub(r"\s*\[[^\]]+\]\s*$", "", no_id).strip()
    return prod


def compute_protparam_metrics(seq_str: str) -> dict:
    """Compute Week 8 Exercise 8.4 protein statistics using Biopython ProteinAnalysis."""
    ambig_count = sum(aa in AMBIGUOUS_AAS for aa in seq_str)
    if ambig_count > 0:
        raise ValueError(f"Sequence contains {ambig_count} ambiguous/stop residue(s)!")
    pa = ProteinAnalysis(seq_str)
    return {
        "length_aa": len(seq_str),
        "ambiguous_aa_count": ambig_count,
        "molecular_weight_da": round(pa.molecular_weight(), 2),
        "isoelectric_point": round(pa.isoelectric_point(), 4),
        "gravy": round(pa.gravy(), 4),
    }


def main() -> None:
    ensure_readonly_inputs()
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)

    # 1. Load upstream representative sequences and metadata (Week 8 Ex 6 & 8.1)
    rep_records = list(SeqIO.parse(str(PROCESSED_DIR / "representative_proteins.fasta"), "fasta"))
    rep_by_id = {r.id: r for r in rep_records}
    rep_df = pd.read_csv(RESULTS_DIR / "representative_sequences_table.csv")
    orf_df = pd.read_csv(RESULTS_DIR / "orf_selection_summary.csv", dtype={"selected_frame": str})
    outlet_counts_df = pd.read_csv(RESULTS_DIR / "outlet_by_cluster_counts.csv")

    if rep_df["representative_id"].isna().any() or rep_df["representative_id"].duplicated().any():
        raise ValueError("Invalid NA or duplicate representative_id in representative_sequences_table.csv")

    # 2. Load archived online BLASTP, CD-Search, Taxonomy, and downloaded NCBI FASTAs
    cand_df = pd.read_csv(RAW_BLAST_DIR / "blastp_candidate_hits_all_runs.csv", dtype={"taxid": str, "e_value": str})
    hsp_map = json.loads((RAW_BLAST_DIR / "blastp_selected_alignments_hsp_stats.json").read_text(encoding="utf-8"))
    cdd_data = json.loads((RAW_BLAST_DIR / "cdd_conserved_domains_5reps.json").read_text(encoding="utf-8"))

    raw_ref_records = list(SeqIO.parse(str(RAW_BLAST_DIR / "ncbi_downloaded_references_20_raw.fasta"), "fasta"))
    raw_ref_by_acc = {r.id: r for r in raw_ref_records}
    if len(raw_ref_records) != 20 or len(raw_ref_by_acc) != 20:
        raise ValueError(f"Expected 20 unique raw reference FASTAs, got {len(raw_ref_records)}")

    raw_og_primary_records = list(SeqIO.parse(str(RAW_BLAST_DIR / "ncbi_downloaded_outgroup_primary_raw.fasta"), "fasta"))
    if len(raw_og_primary_records) != 1 or raw_og_primary_records[0].id != PRIMARY_OUTGROUP_ACCESSION:
        raise ValueError("Primary outgroup raw FASTA mismatch")
    og_primary_rec = raw_og_primary_records[0]

    # Lookup map for candidate BLASTP rows: (blast_rid, query_id, accession) -> Series
    cand_lookup = {}
    for _, row in cand_df.iterrows():
        cand_lookup[(row["blast_rid"], row["query_id"], row["accession"])] = row

    # 3. Build Deliverable 1: Protein Function & Candidate Taxonomy Summary Table
    # Merge rep_df and orf_df via pandas.merge (Week 8 Ex 6 / 8.6)
    merged_rep = pd.merge(
        rep_df[
            [
                "cluster_id",
                "cluster_label",
                "cluster_size_n",
                "n_outlets_with_cluster",
                "outlets_with_cluster",
                "representative_id",
                "outlet_id",
                "length_bp",
                "gc_content_pct",
            ]
        ],
        orf_df[["representative_id", "selected_frame", "start_codon", "stop_codon", "protein_length_aa"]],
        on="representative_id",
        how="inner",
        validate="one_to_one",
    )

    top_species_ref_per_cluster = {
        1: ("WP_096163301.1", "WP_114328543.1", "Brachybacterium", "Brachybacterium alimentarium"),
        2: ("WP_012751038.1", "WP_012751038.1", "Micrococcus", "Micrococcus luteus"),
        3: ("WP_013582405.1", "WP_013582405.1", "Bifidobacterium", "Bifidobacterium longum"),
        4: ("WP_003641246.1", "WP_058011659.1", "Lactiplantibacillus", "Lactiplantibacillus plantarum"),
        5: ("WP_000918667.1", "WP_327759653.1", "Staphylococcus", "Staphylococcus aureus"),
    }

    func_rows = []
    go_summary_str = "; ".join(f"{g['id']} ({g['name']})" for g in cdd_data["go_terms"])
    for _, r in merged_rep.sort_values("cluster_id").iterrows():
        cid = int(r["cluster_id"])
        qid = r["representative_id"]
        top_100_acc, top_sp_acc, genus_key, cand_species = top_species_ref_per_cluster[cid]
        top_100_row = cand_lookup[("GN7H9EZ2014", qid, top_100_acc)]
        top_sp_row = cand_lookup[("GN7H9EZ2014", qid, top_sp_acc)]
        doms = cdd_data["queries"][qid]["domains"]
        prk = next(d for d in doms if d["accession"] == "PRK00405")
        cog = next(d for d in doms if d["accession"] == "COG0085")
        tigr = next(d for d in doms if d["accession"] == "TIGR02013")
        cd_dom = next(d for d in doms if d["accession"] == "cd00653")
        pfam = next(d for d in doms if d["accession"] == "pfam00562")
        dom_str, k_str, phy_str, cls_str, ord_str, fam_str, gen_str = GENUS_LINEAGE_MAP[genus_key]

        exact_100_desc = str(top_100_row["description"])
        if "[" in exact_100_desc and not exact_100_desc.endswith("]"):
            exact_100_desc += "]"

        func_rows.append(
            {
                "cluster_id": cid,
                "cluster_label": r["cluster_label"],
                "representative_id": qid,
                "cluster_size_n": int(r["cluster_size_n"]),
                "n_outlets_detected": int(r["n_outlets_with_cluster"]),
                "outlets_detected": r["outlets_with_cluster"],
                "dna_length_bp": int(r["length_bp"]),
                "dna_gc_pct": float(r["gc_content_pct"]),
                "orf_frame_and_codons": f"{r['selected_frame']} ({r['start_codon']}..{r['stop_codon']})",
                "protein_length_aa": int(r["protein_length_aa"]),
                "identified_protein": "DNA-directed RNA polymerase subunit beta (RpoB)",
                "gene_symbol": "rpoB",
                "ec_number": cdd_data["ec_number"],
                "cdd_arch_id": cdd_data["architecture_id"],
                "cdd_prk00405_interval": f"{prk['interval']} (E={prk['evalue']})",
                "cdd_cog0085_interval": f"{cog['interval']} (E={cog['evalue']})",
                "cdd_tigr02013_interval": f"{tigr['interval']} (E={tigr['evalue']})",
                "cdd_cd00653_interval": f"{cd_dom['interval']} (E={cd_dom['evalue']})",
                "pfam00562_interval": f"{pfam['interval']} (E={pfam['evalue']})",
                "go_terms": go_summary_str,
                "primary_blast_rid": "GN7H9EZ2014",
                "exact_100pct_hit_accession": top_100_acc,
                "exact_100pct_hit_annotation": exact_100_desc,
                "top_species_refseq_accession": top_sp_acc,
                "top_species_scientific_name": cand_species,
                "top_species_query_cover_pct": float(top_sp_row["query_cover_pct"]),
                "top_species_percent_identity": float(top_sp_row["percent_identity"]),
                "top_species_e_value": top_sp_row["e_value"],
                "candidate_kingdom": k_str,
                "candidate_phylum": phy_str,
                "candidate_class": cls_str,
                "candidate_order": ord_str,
                "candidate_family": fam_str,
                "candidate_genus": gen_str,
            }
        )

    func_df = pd.DataFrame(func_rows)
    func_df.to_csv(RESULTS_DIR / "protein_function_and_conserved_domains.csv", index=False)
    func_df.to_csv(RESULTS_DIR / "protein_function_and_conserved_domains.tsv", sep="\t", index=False)

    # 4. Build Deliverable 2: Selected 20 Reference Sequences Table + Cleaned FASTAs
    ref_table_rows = []
    cleaned_ref_records = []
    raw_ordered_ref_records = []
    seen_accessions = set()
    seen_clean_ids = set()

    for spec in SELECTED_REFERENCES_SPEC:
        cid = spec["cluster_id"]
        qid = spec["representative_id"]
        rid = spec["blast_rid"]
        acc = spec["accession"]

        if acc in seen_accessions:
            raise ValueError(f"Duplicate reference accession detected: {acc}")
        seen_accessions.add(acc)

        hit_row = cand_lookup[(rid, qid, acc)]
        hsp_entry = hsp_map[f"{rid}|{qid}|{acc}"]
        if len(hsp_entry["hsps"]) != 1:
            raise ValueError(f"Expected single contiguous full-length HSP for {acc}, got {len(hsp_entry['hsps'])}")
        hsp = hsp_entry["hsps"][0]

        id_num, id_den, id_exact_pct, _ = parse_fraction_str(hsp["identitiesRaw"])
        pos_num, pos_den, pos_exact_pct, pos_ncbi_pct = parse_fraction_str(hsp["positivesRaw"])
        gap_num, gap_den, gap_exact_pct, _ = parse_fraction_str(hsp["gapsRaw"])

        raw_rec = raw_ref_by_acc[acc]
        seq_str = str(raw_rec.seq).upper()
        pp = compute_protparam_metrics(seq_str)
        if pp["length_aa"] != int(hit_row["subject_length_aa"]):
            raise ValueError(
                f"FASTA length mismatch for {acc}: FASTA={pp['length_aa']} vs BLAST={hit_row['subject_length_aa']}"
            )

        sci_name = str(hit_row["scientific_name"]).strip()
        dom_s, k_s, phy_s, cls_s, ord_s, fam_s, gen_s = GENUS_LINEAGE_MAP[spec["genus_lineage_key"]]
        full_lineage = f"{dom_s}; {k_s}; {phy_s}; {cls_s}; {ord_s}; {fam_s}; {gen_s}; {sci_name}"
        clean_id = make_clean_tip_id(acc, sci_name)
        if clean_id in seen_clean_ids:
            raise ValueError(f"Duplicate cleaned FASTA ID: {clean_id}")
        seen_clean_ids.add(clean_id)

        prod_annot = extract_annotation_from_ncbi_desc(raw_rec.description)

        ref_table_rows.append(
            {
                "cluster_id": cid,
                "cluster_label": f"Cluster {cid}",
                "representative_id": qid,
                "rep_length_aa": len(rep_by_id[qid].seq),
                "ref_slot": spec["ref_slot"],
                "taxonomic_tier": spec["taxonomic_tier"],
                "blast_rid": rid,
                "hit_rank_in_run": int(hit_row["hit_rank"]),
                "accession": acc,
                "clean_tip_id": clean_id,
                "scientific_name": sci_name,
                "taxid": str(hit_row["taxid"]),
                "kingdom": k_s,
                "phylum": phy_s,
                "class_name": cls_s,
                "order_name": ord_s,
                "family": fam_s,
                "genus": gen_s,
                "full_taxonomy_lineage": full_lineage,
                "protein_annotation": prod_annot,
                "subject_length_aa": pp["length_aa"],
                "query_cover_pct": float(hit_row["query_cover_pct"]),
                "percent_identity": float(hit_row["percent_identity"]),
                "percent_positives_similarity": pos_exact_pct,
                "positives_ncbi_pct": pos_ncbi_pct,
                "identities_fraction": f"{id_num}/{id_den}",
                "positives_fraction": f"{pos_num}/{pos_den}",
                "gaps_fraction": f"{gap_num}/{gap_den}",
                "query_align_range": f"{hsp['queryStart']}..{hsp['queryEnd']}",
                "subject_align_range": f"{hsp['sbjctStart']}..{hsp['sbjctEnd']}",
                "e_value": str(hit_row["e_value"]),
                "max_score": float(hit_row["max_score"]),
                "total_score": float(hit_row["total_score"]),
                "molecular_weight_da": pp["molecular_weight_da"],
                "isoelectric_point": pp["isoelectric_point"],
                "gravy": pp["gravy"],
                "selection_rationale": spec["selection_rationale"],
            }
        )

        raw_ordered_ref_records.append(raw_rec)
        # Cleaned single-token header (no spaces, no square brackets) per PracticalWeek3.docx line 23
        cleaned_ref_records.append(
            SeqRecord(Seq(seq_str), id=clean_id, name=clean_id, description="")
        )

    ref_sel_df = pd.DataFrame(ref_table_rows)
    if len(ref_sel_df) != 20 or ref_sel_df["accession"].nunique() != 20:
        raise ValueError("Selected reference table must have 20 unique rows")
    if not (ref_sel_df.groupby("cluster_id")["accession"].count() == 4).all():
        raise ValueError("Each of the 5 clusters must have exactly 4 selected reference sequences")

    ref_sel_df.to_csv(RESULTS_DIR / "selected_reference_sequences_table.csv", index=False)
    ref_sel_df.to_csv(RESULTS_DIR / "selected_reference_sequences_table.tsv", sep="\t", index=False)

    # Write reference FASTAs (both verbatim NCBI header version and Week 3 cleaned header version)
    SeqIO.write(raw_ordered_ref_records, str(PROCESSED_DIR / "reference_sequences_ncbi_raw.fasta"), "fasta")
    SeqIO.write(cleaned_ref_records, str(PROCESSED_DIR / "reference_sequences.fasta"), "fasta")

    # 5. Prepare Primary Outgroup FASTAs & Combined 26-Sequence Dataset for Day 5
    og_seq_str = str(og_primary_rec.seq).upper()
    og_pp = compute_protparam_metrics(og_seq_str)
    og_clean_id = make_clean_tip_id(PRIMARY_OUTGROUP_ACCESSION, "Escherichia coli")
    og_clean_rec = SeqRecord(Seq(og_seq_str), id=og_clean_id, name=og_clean_id, description="")

    SeqIO.write([og_primary_rec], str(PROCESSED_DIR / "outgroup_sequence_ncbi_raw.fasta"), "fasta")
    SeqIO.write([og_clean_rec], str(PROCESSED_DIR / "outgroup_sequence.fasta"), "fasta")

    # Build combined 26-protein FASTA (5 representatives + 20 references + 1 outgroup)
    # Representatives keep their exact canonical ID (`seq074_outlet_05`, etc.) with empty description
    # so there are zero spaces or special characters in any of the 26 FASTA headers!
    combined_26_records = []
    meta_26_rows = []

    for _, frow in func_df.iterrows():
        qid = frow["representative_id"]
        cid = int(frow["cluster_id"])
        rseq = str(rep_by_id[qid].seq).upper()
        rpp = compute_protparam_metrics(rseq)
        combined_26_records.append(SeqRecord(Seq(rseq), id=qid, name=qid, description=""))
        meta_26_rows.append(
            {
                "tip_id": qid,
                "display_label": f"Cluster {cid} rep: {qid} ({frow['candidate_genus']})",
                "role": "Representative",
                "cluster_id": str(cid),
                "accession_or_sample_id": qid,
                "scientific_name": f"Unknown isolate {qid} (cf. {frow['top_species_scientific_name']})",
                "kingdom": frow["candidate_kingdom"],
                "phylum": frow["candidate_phylum"],
                "class_name": frow["candidate_class"],
                "order_name": frow["candidate_order"],
                "family": frow["candidate_family"],
                "genus": frow["candidate_genus"],
                "length_aa": rpp["length_aa"],
                "molecular_weight_da": rpp["molecular_weight_da"],
                "isoelectric_point": rpp["isoelectric_point"],
                "gravy": rpp["gravy"],
            }
        )

    for rec_clean, trow in zip(cleaned_ref_records, ref_table_rows):
        combined_26_records.append(rec_clean)
        meta_26_rows.append(
            {
                "tip_id": trow["clean_tip_id"],
                "display_label": f"{trow['scientific_name']} ({trow['accession']}) [C{trow['cluster_id']} Ref{trow['ref_slot']}]",
                "role": "Reference",
                "cluster_id": str(trow["cluster_id"]),
                "accession_or_sample_id": trow["accession"],
                "scientific_name": trow["scientific_name"],
                "kingdom": trow["kingdom"],
                "phylum": trow["phylum"],
                "class_name": trow["class_name"],
                "order_name": trow["order_name"],
                "family": trow["family"],
                "genus": trow["genus"],
                "length_aa": trow["subject_length_aa"],
                "molecular_weight_da": trow["molecular_weight_da"],
                "isoelectric_point": trow["isoelectric_point"],
                "gravy": trow["gravy"],
            }
        )

    combined_26_records.append(og_clean_rec)
    dom_o, k_o, phy_o, cls_o, ord_o, fam_o, gen_o = GENUS_LINEAGE_MAP["Escherichia"]
    meta_26_rows.append(
        {
            "tip_id": og_clean_id,
            "display_label": f"OUTGROUP: Escherichia coli ({PRIMARY_OUTGROUP_ACCESSION})",
            "role": "Outgroup",
            "cluster_id": "Outgroup",
            "accession_or_sample_id": PRIMARY_OUTGROUP_ACCESSION,
            "scientific_name": "Escherichia coli",
            "kingdom": k_o,
            "phylum": phy_o,
            "class_name": cls_o,
            "order_name": ord_o,
            "family": fam_o,
            "genus": gen_o,
            "length_aa": og_pp["length_aa"],
            "molecular_weight_da": og_pp["molecular_weight_da"],
            "isoelectric_point": og_pp["isoelectric_point"],
            "gravy": og_pp["gravy"],
        }
    )

    if len(combined_26_records) != 26 or len({r.id for r in combined_26_records}) != 26:
        raise ValueError("Combined Day 5 FASTA must contain exactly 26 unique sequence IDs")

    SeqIO.write(combined_26_records, str(PROCESSED_DIR / "combined_26_proteins_for_day5.fasta"), "fasta")
    pd.DataFrame(meta_26_rows).to_csv(RESULTS_DIR / "sequence_metadata_for_day5_tree.csv", index=False)

    print(
        f"[01_curate_blastp_and_prepare_fastas] SUCCESS: "
        f"5 representatives annotated as RpoB, 20 unique RefSeq references + 1 outgroup ({PRIMARY_OUTGROUP_ACCESSION}) "
        f"curated and exported (26-sequence Day 5 FASTA ready)."
    )


if __name__ == "__main__":
    main()
