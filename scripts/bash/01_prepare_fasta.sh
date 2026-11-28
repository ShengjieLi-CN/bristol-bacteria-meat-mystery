#!/usr/bin/env bash
# ==============================================================================
# Script: 01_prepare_fasta.sh
# Course: BIOLM0052 Introduction to Bioinformatics (2026)
# Task:   Day 1 - Prepare the data (Pipeline Analysis Brief Step 1)
# Description:
#   1. Uses repository-internal DAY1/data/raw/sequences_by_outlet as the default
#      primary input so the DAY1 repository is 100% standalone-reproducible.
#      (If data/raw/sequences_by_outlet does not exist yet on initial setup,
#      it bootstraps from ../sequences_by_outlet or a user-supplied path $1.)
#   2. Enforces read-only permissions (chmod 444) on raw backup FASTA files.
#   3. Copies all 100 FASTA files into a single working directory
#      (DAY1/data/processed/sequences_with_outlet/), appending the outlet name
#      to each sequence header (>seqXXX_outlet_YY).
#   4. Combines all modified FASTA files into multi-FASTA files for downstream
#      R (Week 5 PCoA & clustering) and Python (Week 7/8 ORF & translation).
# Usage:
#   bash scripts/01_prepare_fasta.sh [OPTIONAL_EXTERNAL_RAW_DIR]
# ==============================================================================

set -euo pipefail

# Resolve the repository root relative to this script (scripts/bash/ -> repo root)
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(cd "${SCRIPT_DIR}/../.." && pwd)"
WORKSPACE_DIR="${ROOT_DIR}/data/raw"

RAW_BACKUP_DIR="${ROOT_DIR}/data/raw/sequences_by_outlet"
SINGLE_WORK_DIR="${ROOT_DIR}/data/processed/sequences_with_outlet"
COMBINED_BY_ID="${ROOT_DIR}/data/processed/all_sequences_combined.fasta"
COMBINED_BY_OUTLET="${ROOT_DIR}/data/processed/all_sequences_by_outlet.fasta"

# Determine input source:
# 1. If user explicitly passed $1, use $1.
# 2. Otherwise, if repository-internal data/raw/sequences_by_outlet exists, use it directly
#    (enables standalone reproduction when DAY1 is copied anywhere on its own).
# 3. Otherwise, fallback to ../sequences_by_outlet to bootstrap data/raw/sequences_by_outlet.
if [[ $# -ge 1 && -n "${1}" ]]; then
    RAW_SOURCE_DIR="$(cd "${1}" && pwd)"
elif [[ -d "${RAW_BACKUP_DIR}" ]]; then
    RAW_SOURCE_DIR="${RAW_BACKUP_DIR}"
elif [[ -d "${WORKSPACE_DIR}/sequences_by_outlet" ]]; then
    RAW_SOURCE_DIR="${WORKSPACE_DIR}/sequences_by_outlet"
else
    echo "ERROR: Raw input directory not found at ${RAW_BACKUP_DIR} or ${WORKSPACE_DIR}/sequences_by_outlet" >&2
    exit 1
fi

echo "=== [Step 1] Checking Raw Input Data ==="
echo "Using raw input directory: ${RAW_SOURCE_DIR}"

outlet_dir_count=$(find "${RAW_SOURCE_DIR}" -mindepth 1 -maxdepth 1 -type d -name "outlet_*" | wc -l)
orig_count=$(find "${RAW_SOURCE_DIR}" -mindepth 2 -maxdepth 2 -type f -name "*.fasta" | wc -l)
echo "Found ${outlet_dir_count} outlet directories and ${orig_count} raw FASTA files"
if [[ "${outlet_dir_count}" -ne 8 || "${orig_count}" -ne 100 ]]; then
    echo "ERROR: Expected 8 outlet directories and 100 raw FASTA files, found ${outlet_dir_count} dirs and ${orig_count} files" >&2
    exit 1
fi

echo "=== [Step 2] Ensuring Read-Only Raw Data Backup in DAY1/data/raw/ ==="
if [[ "${RAW_SOURCE_DIR}" != "${RAW_BACKUP_DIR}" ]]; then
    mkdir -p "${RAW_BACKUP_DIR}"
    # Temporarily allow overwrite if files existed as 444
    chmod -R u+w "${RAW_BACKUP_DIR}" 2>/dev/null || true
    cp -r "${RAW_SOURCE_DIR}/"outlet_* "${RAW_BACKUP_DIR}/"
fi

# Enforce read-only file permissions (444) on all raw backup FASTA files
chmod 444 "${RAW_BACKUP_DIR}"/outlet_*/*.fasta
backup_count=$(find "${RAW_BACKUP_DIR}" -mindepth 2 -maxdepth 2 -type f -name "*.fasta" | wc -l)
echo "Verified ${backup_count} raw FASTA files (permissions set to read-only 0444) in ${RAW_BACKUP_DIR}"

echo "=== [Step 3] Copying FASTA Files to Single Working Directory & Adding Outlet to Header ==="
mkdir -p "${SINGLE_WORK_DIR}"
rm -f "${SINGLE_WORK_DIR}/"*.fasta "${COMBINED_BY_ID}" "${COMBINED_BY_OUTLET}"

# Loop over each outlet directory in RAW_BACKUP_DIR in deterministic sorted order
for outlet_path in "${RAW_BACKUP_DIR}"/outlet_*; do
    if [[ -d "${outlet_path}" ]]; then
        outlet_name="$(basename "${outlet_path}")"
        for fasta_file in "${outlet_path}"/*.fasta; do
            filename="$(basename "${fasta_file}")"
            target_file="${SINGLE_WORK_DIR}/${filename}"

            # Copy into single working directory while appending _<outlet_name> to the '>' header line
            # Using underscore (>seq013_outlet_01) avoids whitespace truncation in Biopython (SeqRecord.id),
            # R (ape::read.dna), BLAST, and Clustal Omega.
            sed "s/^>\(.*\)/>\\1_${outlet_name}/" "${fasta_file}" > "${target_file}"
            chmod 644 "${target_file}"

            # Ensure trailing newline when appending to combined file grouped by outlet
            cat "${target_file}" >> "${COMBINED_BY_OUTLET}"
            if [[ -n "$(tail -c 1 "${target_file}")" ]]; then
                echo "" >> "${COMBINED_BY_OUTLET}"
            fi
        done
    fi
done

echo "=== [Step 4] Building Combined Multi-FASTA Sorted by Sequence ID (seq001..seq100) ==="
for fasta_file in "${SINGLE_WORK_DIR}"/seq*.fasta; do
    cat "${fasta_file}" >> "${COMBINED_BY_ID}"
    if [[ -n "$(tail -c 1 "${fasta_file}")" ]]; then
        echo "" >> "${COMBINED_BY_ID}"
    fi
done

single_count=$(find "${SINGLE_WORK_DIR}" -maxdepth 1 -type f -name "*.fasta" | wc -l)
combined_id_count=$(grep -c "^>" "${COMBINED_BY_ID}")
combined_outlet_count=$(grep -c "^>" "${COMBINED_BY_OUTLET}")

echo "Processed files in single working directory (${SINGLE_WORK_DIR}): ${single_count}"
echo "Sequences in ${COMBINED_BY_ID}: ${combined_id_count}"
echo "Sequences in ${COMBINED_BY_OUTLET}: ${combined_outlet_count}"
echo "=== DONE: 01_prepare_fasta.sh completed successfully ==="
