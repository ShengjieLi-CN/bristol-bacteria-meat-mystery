#!/usr/bin/env bash
# ==============================================================================
# run_all.sh - reproduce the Bristol Bacteria Meat Mystery analysis end to end
# Run from anywhere: the script resolves the repository root itself.
# ==============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"
cd "${ROOT_DIR}"

PYTHON="${PYTHON:-python3}"
RSCRIPT="${RSCRIPT:-Rscript}"

# Resolve optional repository-local tool binaries.
if [[ -z "${CLUSTALO_BIN:-}" && -x "${ROOT_DIR}/tools/clustalo" ]]; then
    export CLUSTALO_BIN="${ROOT_DIR}/tools/clustalo"
fi
if [[ -z "${TRIMAL_BIN:-}" && -x "${ROOT_DIR}/tools/trimal" ]]; then
    export TRIMAL_BIN="${ROOT_DIR}/tools/trimal"
fi

for tool in "${PYTHON}" "${RSCRIPT}"; do
    command -v "${tool}" >/dev/null 2>&1 || { echo "ERROR: ${tool} not found on PATH" >&2; exit 1; }
done
[[ -n "${CLUSTALO_BIN:-}" ]] || command -v clustalo >/dev/null 2>&1 || {
    echo "ERROR: Clustal Omega not found. Set CLUSTALO_BIN or put clustalo on PATH." >&2; exit 1; }
[[ -n "${TRIMAL_BIN:-}" ]] || command -v trimal >/dev/null 2>&1 || {
    echo "ERROR: TrimAl not found. Set TRIMAL_BIN or put trimal on PATH." >&2; exit 1; }

run_step () {
    echo
    echo "======================================================================"
    echo "  $1"
    echo "======================================================================"
    shift
    "$@"
}

run_step "Stage 1a - collect FASTA files and tag headers"   bash scripts/bash/01_prepare_fasta.sh
run_step "Stage 1b - sequence quality control"               bash scripts/bash/02_qc_sequences.sh
run_step "Stage 1c - sample information table"               "${PYTHON}" scripts/python/01_generate_sample_table.py
run_step "Stage 2a - DNA multiple sequence alignment"        "${PYTHON}" scripts/python/02_align_dna_clustalo.py
run_step "Stage 2b - PCoA, k-means and silhouette"           "${RSCRIPT}" scripts/R/01_pcoa_kmeans_silhouette.R
run_step "Stage 3a - representative sequence selection"      "${PYTHON}" scripts/python/03_select_representatives.py
run_step "Stage 3b - ORF prediction and translation"         "${PYTHON}" scripts/python/04_predict_orfs_translate.py
run_step "Stage 3c - pandas tabular summaries"                "${PYTHON}" scripts/python/05_pandas_summaries.py
run_step "Stage 4a - BLASTP curation, references, outgroup"  "${PYTHON}" scripts/python/06_curate_blastp_references.py
run_step "Stage 4b - outgroup and downstream MSA checks"     "${PYTHON}" scripts/python/07_verify_outgroup_msa.py
run_step "Stage 4c - R phylogenetics compatibility check"    "${RSCRIPT}" scripts/R/02_verify_phylo_compatibility.R
run_step "Stage 5a - protein MSA and trimming"               "${PYTHON}" scripts/python/08_protein_msa_trimming.py
run_step "Stage 5b - model selection, tree and bootstraps"   "${RSCRIPT}" scripts/R/03_estimate_tree.R
run_step "Stage 5c - taxonomic synthesis"                    "${PYTHON}" scripts/python/09_synthesise_taxonomy.py

echo
echo "Pipeline completed successfully. Results are in results/."
