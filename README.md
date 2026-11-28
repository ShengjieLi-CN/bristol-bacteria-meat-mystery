# Bristol Bacteria Meat Mystery — bacterial RpoB amplicon analysis

**Course:** BIOLM0052 Introduction to Bioinformatics (2026)  
**Assignment:** Pipeline Analysis Brief — *Bristol Bacteria Meat Mystery*  
**Repository:** https://github.com/ShengjieLi-CN/bristol-bacteria-meat-mystery

This repository contains the complete, reproducible analysis behind the written report: from 100 quality-trimmed bacterial DNA reads collected at eight fictional Bristol food outlets, through sequence clustering, ORF prediction and translation, BLASTP-based identification, multiple sequence alignment and outgroup-rooted phylogeny.

---

## 1. Research purpose

A simulated food-poisoning outbreak was referred to the UK Health Security Agency. Bacteria were isolated from late-night fast-food meat samples at eight outlets (`outlet_01`–`outlet_08`), and an unidentified protein-coding region was sequenced from each isolate. The 100 reads were already quality-trimmed but unannotated.

The analysis asks five questions:

1. How many distinct bacterial sequence groups are represented, and at which outlets does each occur?
2. What protein do the sequences encode?
3. Which bacterial taxa do the groups represent?
4. Does the sequence and phylogenetic evidence support a likely pathogen and a set of implicated outlets?
5. What are the limitations and uncertainties of that interpretation?

### Summary of findings

- The 100 DNA sequences fall into **five robust sequence groups** (k = 5; mean silhouette 0.8123; identical partition across five distance schemes, ARI = 1.0000).
- All five representatives encode the bacterial **DNA-directed RNA polymerase β subunit (RpoB, EC 2.7.7.6)**, translated from the full-length forward +1 frame using NCBI Genetic Code Table 11.
- The groups correspond to five actinobacterial or bacillotan taxa:
  - **Cluster 1** — *Brachybacterium* (Actinomycetota, Dermabacteraceae), found at 8/8 outlets.
  - **Cluster 2** — *Micrococcus* (Actinomycetota, Micrococcaceae), 7/8 outlets.
  - **Cluster 3** — *Bifidobacterium* (Actinomycetota, Bifidobacteriaceae), 6/8 outlets.
  - **Cluster 4** — *Lactiplantibacillus* (Bacillota, Lactobacillaceae), 8/8 outlets.
  - **Cluster 5** — ***Staphylococcus aureus* species complex** (Bacillota, Staphylococcaceae), found **only at `outlet_01` (9 sequences) and `outlet_02` (8 sequences)**.
- The rooted ML tree (LG+G4+I+F, 500 bootstrap replicates) recovers the five groups as monophyletic clades with high support. Cluster 5 is nested within the *S. aureus* / *S. argenteus* clade, separate from coagulase-negative *S. epidermidis*.
- The evidence therefore points to an **S. aureus-complex contamination signal restricted to two outlets**, superimposed on a background of environmental/dairy-associated Actinomycetota and lactic-acid Bacillota present at most outlets. Because only a single locus (rpoB) was sequenced, the organism is reported at species-complex level, and no claim is made about enterotoxin gene expression or clinical isolate identity.

---

## 2. Directory structure

```text
.
├── README.md
├── requirements.txt                   # pinned Python packages (Biopython 1.83)
├── install_r_deps.R                   # installs CRAN packages + treesurgeon from GitHub
├── data/
│   ├── raw/
│   │   ├── sequences_by_outlet/       # 100 original FASTA files, 8 outlet folders (unmodified)
│   │   └── blast/                     # archived NCBI BLASTP, CD-Search and taxonomy records
│   └── processed/
│       ├── sequences_with_outlet/     # per-read FASTA with outlet-tagged headers
│       ├── all_sequences_combined.fasta
│       ├── all_sequences_aligned.fasta
│       ├── sample_info_table.csv      # 100-sample metadata/QC table
│       ├── representative_dna_sequences.fasta
│       ├── representative_proteins.fasta
│       ├── reference_sequences.fasta  # 20 RefSeq RpoB references
│       ├── outgroup_sequence.fasta    # E. coli K-12 outgroup
│       └── combined_26_proteins_for_day5.fasta
├── scripts/
│   ├── run_all.sh                     # runs the whole pipeline in order
│   ├── bash/
│   │   ├── 01_prepare_fasta.sh
│   │   └── 02_qc_sequences.sh
│   ├── python/
│   │   ├── 01_generate_sample_table.py
│   │   ├── 02_align_dna_clustalo.py
│   │   ├── 03_select_representatives.py
│   │   ├── 04_predict_orfs_translate.py
│   │   ├── 05_pandas_figures.py
│   │   ├── 06_curate_blastp_references.py
│   │   ├── 07_verify_outgroup_msa.py
│   │   ├── 08_protein_msa_trimming.py
│   │   └── 09_synthesise_taxonomy.py
│   └── R/
│       ├── 01_pcoa_kmeans_silhouette.R
│       ├── 02_verify_phylo_compatibility.R
│       └── 03_estimate_tree.R
├── results/
│   ├── tables/                        # all CSV/TSV result tables, logs and QC reports
│   ├── figures/                       # PNG/SVG/PDF figures, including the three required figures
│   ├── alignments/                    # DNA and protein alignments, guide trees, distance matrices
│   └── trees/                         # rooted Newick/Nexus trees and bootstrap trees
└── docs/
    ├── decisions.txt                  # method choices and every manual operation
    ├── ai-use.txt                     # AI declaration and full prompt log
    └── reports/                       # day-by-day working reports and verification records
```

---

## 3. Run order

All commands are run **from the repository root**. The pipeline is strictly sequential: each stage writes files that the next stage reads.

```bash
# Stage 1 — data preparation and QC
bash scripts/bash/01_prepare_fasta.sh
bash scripts/bash/02_qc_sequences.sh
python3 scripts/python/01_generate_sample_table.py

# Stage 2 — DNA alignment, distances, PCoA, k-means, silhouette
python3 scripts/python/02_align_dna_clustalo.py
Rscript  scripts/R/01_pcoa_kmeans_silhouette.R

# Stage 3 — representative sequences, ORFs and translation
python3 scripts/python/03_select_representatives.py
python3 scripts/python/04_predict_orfs_translate.py
python3 scripts/python/05_pandas_figures.py

# Stage 4 — BLASTP curation, references and outgroup
python3 scripts/python/06_curate_blastp_references.py
python3 scripts/python/07_verify_outgroup_msa.py
Rscript  scripts/R/02_verify_phylo_compatibility.R

# Stage 5 — protein MSA, trimming, phylogeny, synthesis
python3 scripts/python/08_protein_msa_trimming.py
Rscript  scripts/R/03_estimate_tree.R
python3 scripts/python/09_synthesise_taxonomy.py
```

Or run everything with:

```bash
bash scripts/run_all.sh
```

Stages 2 and 5 require `clustalo` on `PATH` (or `CLUSTALO_BIN`). Stage 5 also requires `trimal` (or `TRIMAL_BIN`). The scripts resolve each tool from the environment variable first, then `tools/`, then `PATH`. If the tools are installed in `tools/`, they are picked up automatically.

### Reproducibility check

A clean-room run from `data/raw/` only (no committed results, no `data/processed/`) completed all 14 stages. Result tables, alignments and Newick trees were byte-identical to the committed versions; PNG figures were pixel-identical. The full test protocol, environment table and comparison are in [`docs/reproducibility.md`](docs/reproducibility.md).

**Expected outputs of each stage**

| Stage | Main outputs |
|---|---|
| 1 | `all_sequences_combined.fasta`, `sample_info_table.csv`, `bash_qc_report.txt` |
| 2 | `all_sequences_aligned.fasta`, `pcoa_coordinates_and_clusters.csv`, `fig1_pcoa_by_outlet`, `fig2_pcoa_by_cluster` |
| 3 | `representative_sequences_table.csv`, `orf_selection_summary.csv`, `representative_proteins.fasta` |
| 4 | `selected_reference_sequences_table.csv`, `outgroup_selection_and_candidates_table.csv`, `combined_26_proteins_for_day5.fasta` |
| 5 | `rpob_26_trimmed_automated1.fasta`, `ml_best_LG_G4_I_F_automated1_rooted_bs500.nwk`, `fig3_rooted_phylogenetic_tree`, `group_taxonomic_judgements_and_uncertainties.csv` |

---

## 4. Dependencies and parameters

### Software

| Tool | Version used | Role |
|---|---|---|
| GNU Bash | ≥ 5.0 | file collection, header tagging, QC gates |
| Python | 3.12.3 | ORF prediction, translation, table handling, figures |
| Biopython | 1.83 | `SeqIO`, `AlignIO`, `Bio.Seq.translate`, `Phylo`, `ProtParam` |
| pandas / NumPy / SciPy / Matplotlib | 3.1.1 / 2.x / 1.x / 3.x | tables, statistics, diagnostic figures |
| R | 4.3.3 | distance, PCoA, clustering, phylogenetics, figures |
| ape | 5.8-1 | `dist.dna`, `dist.aa`, `nj`, `root`, `read.FASTA` |
| cluster | 2.1.6 | `silhouette` |
| ggplot2 / gridExtra | 4.0.4 / 2.3.1 | PCoA, silhouette and distribution figures |
| phangorn | 2.12.1 | `pml`, `optim.pml`, `bootstrap.pml`, AIC model selection |
| phytools | 2.5-2 | `cophylo` NJ/ML comparison |
| treesurgeon | 0.1.0 | outgroup rooting and clade support |
| Clustal Omega | 1.2.4 | DNA and protein multiple sequence alignment |
| TrimAl | 1.5.rev1 | alignment trimming |

### Python environment

The exact Python versions used for the reported results are pinned in `requirements.txt`:

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

Biopython **must not be upgraded blindly**. Releases after 1.87 renamed `ProteinAnalysis.get_amino_acids_percent()` to the `amino_acids_percent` property; `scripts/python/04_predict_orfs_translate.py` now supports both APIs, but 1.83 is the version used for every reported output and is the pinned version in `requirements.txt`.

### R environment

Run the installer once:

```bash
Rscript install_r_deps.R
```

This installs `ape`, `cluster`, `ggplot2`, `gridExtra`, `phangorn` and `phytools` from CRAN, then `treesurgeon` from GitHub. `treesurgeon` is **not on CRAN**; it lives at `github.com/evo-palaeo/treesurgeon`. Its dependency chain (TreeDist / Quartet → fs / shiny) needs the libuv development headers, so on Ubuntu/Debian run:

```bash
sudo apt-get install libuv1-dev
Rscript -e 'remotes::install_github("evo-palaeo/treesurgeon")'
```

### Alignment tools

Clustal Omega and TrimAl are available from Ubuntu/Debian as `clustalo` and `trimal`, or as precompiled binaries placed in `tools/`.

### Key parameters

| Step | Parameter |
|---|---|
| Header tagging | append `_outlet_XX` to each FASTA header |
| DNA MSA | Clustal Omega `--seqtype=DNA --outfmt=fasta --output-order=input-order` |
| DNA distance | `ape::dist.dna(model="JC69", pairwise.deletion=TRUE)` |
| PCoA | `cmdscale(k=10, eig=TRUE)` |
| k-means | Hartigan–Wong, `nstart=50`, `iter.max=100`, `set.seed(123)` |
| k scan | k = 2–10, silhouette on PCoA1–10 |
| Representative | full-length coding sequence, minimum mean within-cluster JC69 distance |
| ORF | 6 frames, NCBI Table 11, start ATG/GTG/TTG, stop TAA/TAG/TGA, 0 internal stops |
| BLASTP | NCBI `nr`, `Max target = 500`, `blastp` |
| Protein MSA | Clustal Omega, 26 sequences |
| Trimming | TrimAl `-automated1` (primary); `-gappyout`, strict no-gap and untrimmed as controls |
| Substitution model | AIC comparison of 12 models; `LG+G4+I+F` selected |
| Tree | ML with NNI; NJ with BLOSUM62 and LG as controls |
| Bootstrap | 500 ML replicates, `set.seed(2026)`; 200/1,000 for sensitivity analyses |
| Outgroup | `WP_195184466.1` *Escherichia coli* K-12 |

---

## 5. Manual steps

These steps cannot be reproduced by a script alone and are recorded in `docs/decisions.txt`.

1. **NCBI BLASTP (online).** The five predicted proteins were submitted to the NCBI Protein BLAST server against `nr`, maximum 500 target sequences. Three search sets were used: a primary search (RID `GN7H9EZ2014`), and two *Staphylococcus*-restricted searches (RIDs `GN9742Z0016`, `GN9MUAD5016`). Hits, HSP statistics and search metadata were saved to `data/raw/blast/`.
2. **NCBI CD-Search (v3.21).** Conserved domains of the five proteins were checked and the result JSON archived.
3. **Reference and outgroup download.** Twenty RefSeq protein records (four per group) and the *E. coli* outgroup were downloaded from NCBI. Raw downloads and cleaned copies are kept under `data/raw/blast/` and `data/processed/`.
4. **Tool installation.** Clustal Omega 1.2.4 and TrimAl 1.5 were installed locally; their binaries are not committed. Set `CLUSTALO_BIN` and `TRIMAL_BIN` if they are not on `PATH`.
5. **Taxonomic review.** Each BLAST hit was checked against NCBI Taxonomy to confirm the genus/family assignment before it was used as a reference.

The reference-selection table records, for every accession, the identity, coverage, E-value, taxonomic rank and the reason it was chosen. The selection is encoded in `scripts/python/06_curate_blastp_references.py`, so re-running the script reproduces the 26-sequence data set from the archived BLAST files without a network connection.

---

## 6. Why these methods

- **Align before measuring distance.** The reads vary from 3,126 to 3,615 bp. Without an alignment, "pairwise distance" would compare non-homologous bases. Clustal Omega is the aligner taught in Weeks 3 and 8.
- **JC69 with pairwise deletion.** JC69 is the course-standard correction for multiple substitutions. Pairwise deletion keeps the maximum number of shared sites (2,883–3,615 per pair). Raw p-distance and K80 were run as controls; all five aligned-data schemes produced the same five groups (ARI = 1.0), so the result is not an artefact of the distance model.
- **k chosen by silhouette, not by assumption.** k-means was run for k = 2–10 and the silhouette maximum selected k = 5 (0.8123). This was an explicit correction to an earlier draft in which five groups were assumed in advance.
- **Representatives chosen by a coding-aware medoid rule.** Truncated reads would distort the protein alignment and ORF comparison, so only full-length, coding-complete sequences were eligible; among those, the medoid minimises within-group evolutionary distance.
- **Six-frame ORF search with Table 11.** Bacterial CDSs can start with TTG or GTG, not only ATG. Using all six frames and the bacterial start set recovered full-length RpoB genes; forcing the first internal ATG would have removed 47–98 N-terminal residues.
- **Four references per group with taxonomic breadth.** One closest species, two congeners and one sister genus give the tree enough taxonomic context to test monophyly without turning the analysis into a genus-level survey.
- **A distant but genuine orthologue as outgroup.** *E. coli* RpoB is a full-length orthologue from a different bacterial supergroup (Gracilicutes) than the ingroup (Actinomycetota/Bacillota), so it roots the tree without favouring any ingroup clade. Four alternative outgroups were compared quantitatively.
- **Trimming is evaluated, not assumed.** TrimAl `-automated1` removes indel-dominated columns (gaps 24.05% → 3.24%) while retaining 90.1% of parsimony-informative sites. Untrimmed, `-gappyout` and strict no-gap trees were compared; the ingroup topology is unchanged.
- **Model-based ML with an explicit AIC choice.** LG+G4+I+F was selected over 11 alternatives (ΔAIC ≥ 98.3). NJ trees are reported as independent controls, and the NJ/ML comparison is visualised with a cophylogram and Robinson–Foulds distance.
- **Species-complex language.** A single rpoB locus can place Cluster 5 confidently in the *S. aureus* complex but cannot formally distinguish *S. aureus* from *S. argenteus* or prove enterotoxin production. The report uses the conservative rank.

---

## 7. Where the results are

### Required figures

| Figure | File |
|---|---|
| Fig. 1 — PCoA coloured by outlet | `results/figures/fig1_pcoa_by_outlet.png` (SVG alongside) |
| Fig. 2 — PCoA coloured by sequence group | `results/figures/fig2_pcoa_by_cluster.png` (SVG alongside) |
| Fig. 3 — rooted phylogenetic tree | `results/figures/fig3_rooted_phylogenetic_tree.png` (SVG, PDF alongside) |

### Key tables

| Content | File |
|---|---|
| 100-sample metadata and QC | `data/processed/sample_info_table.csv` |
| Per-outlet summary | `data/processed/outlet_summary_stats.csv` |
| Distance-method comparison | `results/tables/distance_methods_comparison.csv` |
| PCoA coordinates, cluster and silhouette | `results/tables/pcoa_coordinates_and_clusters.csv` |
| Silhouette by k | `results/tables/silhouette_by_k.csv` |
| Outlet × group counts / proportions | `results/tables/outlet_by_cluster_counts.csv`, `outlet_by_cluster_proportions.csv` |
| Representative selection | `results/tables/representative_sequences_table.csv` |
| Six-frame ORF candidates and selection | `results/tables/orf_6frame_candidates_all_reps.csv`, `orf_selection_summary.csv` |
| Protein function and domains | `results/tables/protein_function_and_conserved_domains.csv` |
| 20 selected references | `results/tables/selected_reference_sequences_table.csv` |
| Outgroup comparison | `results/tables/outgroup_selection_and_candidates_table.csv` |
| Protein MSA and trimming statistics | `results/tables/msa_trimming_comparison.csv`, `msa_region_quality_summary.csv` |
| AIC model selection | `results/tables/aa_substitution_model_selection_aic.csv` |
| Bootstrap support per clade | `results/tables/clade_bootstrap_support_summary.csv` |
| NJ vs ML comparison | `results/tables/phylogenetic_methods_and_trimming_comparison.csv` |
| Group taxonomy and uncertainty | `results/tables/group_taxonomic_judgements_and_uncertainties.csv` |
| Uncertainty matrix | `results/tables/uncertainty_matrix_across_pipeline.csv` |

### Alignments and trees

| Content | File |
|---|---|
| DNA MSA (100 × 3,897) | `data/processed/all_sequences_aligned.fasta` |
| Protein MSA, untrimmed (26 × 1,563) | `results/alignments/rpob_26_untrimmed_clustalo.fasta` |
| Protein MSA, TrimAl primary (26 × 1,169) | `results/alignments/rpob_26_trimmed_automated1.fasta` |
| Strict no-gap core (26 × 1,038) | `results/alignments/rpob_26_trimmed_strict_nogaps.fasta` |
| Primary rooted ML tree with bootstrap | `results/trees/ml_best_LG_G4_I_F_automated1_rooted_bs500.nwk` |
| Human-readable tip labels | `results/trees/ml_best_LG_G4_I_F_automated1_display_labels.nwk` |
| NJ control trees | `results/trees/nj_blosum62_automated1_rooted_bs1000.nwk`, `nj_lg_automated1_rooted_bs1000.nwk` |

---

## 8. Data provenance and limitations

- The 100 raw FASTA files are unmodified copies of the supplied `sequences_by_outlet` data; all derived files can be regenerated from them.
- The BLAST searches were run against the NCBI `nr` database on 2026-11-27/28. Database contents change over time, so exact hit lists may differ on re-running the online search. The archived raw results are the evidence used here.
- `rpoB` is a single protein-coding locus. It is informative at genus and species-complex level but cannot resolve very recent species boundaries, horizontal gene transfer, or phenotypic traits such as enterotoxin production.
- A sequence group is an operational cluster, not a formally described species.
- No clinical isolates, viable-cell counts or toxin assays were available, so the link between the two outlets and the human cases is an inference from sequence evidence alone.
- The tree is a single-locus gene tree, not a species tree; bootstrap support measures reproducibility of the alignment signal, not the probability that a clade is biologically true.

---

## 9. AI use

The declaration, the list of tasks AI assisted with, verification steps and the full prompt log are in [`docs/ai-use.txt`](docs/ai-use.txt).

## 10. Method and manual-operation log

Every decision, parameter and manual NCBI step is recorded in [`docs/decisions.txt`](docs/decisions.txt). Day-level working reports and manual-step logs are in `docs/reports/`; paths quoted inside those historical documents refer to the original `DAY1`–`DAY5` working folders, not to this repository layout.
