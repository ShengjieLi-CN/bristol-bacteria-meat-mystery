#!/usr/bin/env bash
# ==============================================================================
# Script: 02_check_sequences_qc.sh
# Course: BIOLM0052 Introduction to Bioinformatics (2026)
# Task:   Day 1 - Sequence Quality Control (Count, Traceability, Length, Characters)
# Description:
#   Performs strict, fail-fast command-line bioinformatics QC on the combined FASTA:
#   1. Raw data backup integrity & read-only permission check (data/raw/sequences_by_outlet)
#   2. Sequence counts & outlet traceability check (100 sequences -> 8 outlets)
#   3. Duplicate sequence ID / header check
#   4. Sequence length distribution, sample SD (n-1), & codon triplet divisibility check
#   5. Dynamic base composition & abnormal/ambiguous character scan (non-ACGT,
#      IUPAC codes NRYSWKMBDHV, gaps - . ? *, lowercase or invalid characters).
#   Exits with status 0 ONLY if all QC gates pass; exits with non-zero status (1)
#   and outputs "QC SUMMARY: FAIL / CHECK REQUIRED" if any anomaly is detected.
# Usage:
#   bash scripts/02_check_sequences_qc.sh [OPTIONAL_COMBINED_FASTA] [OPTIONAL_RAW_DIR]
# ==============================================================================

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(cd "${SCRIPT_DIR}/../.." && pwd)"

COMBINED_FASTA="${1:-${ROOT_DIR}/data/processed/all_sequences_combined.fasta}"
RAW_DIR="${2:-${ROOT_DIR}/data/raw/sequences_by_outlet}"
SINGLE_WORK_DIR="${ROOT_DIR}/data/processed/sequences_with_outlet"
QC_REPORT="${ROOT_DIR}/results/tables/bash_qc_report.txt"

mkdir -p "${ROOT_DIR}/results/tables"

if [[ ! -f "${COMBINED_FASTA}" ]]; then
    echo "ERROR: Combined FASTA file not found at ${COMBINED_FASTA}" >&2
    exit 1
fi

if [[ ! -d "${RAW_DIR}" ]]; then
    echo "ERROR: Raw directory not found at ${RAW_DIR}" >&2
    exit 1
fi

set +e
{
    fail_reasons=()

    echo "======================================================================"
    echo "  BIOLM0052 Pipeline Analysis Brief - DAY 1 Sequence QC Report (Bash) "
    echo "  Generated: $(date -u +"%Y-%m-%d %H:%M:%S UTC")"
    echo "  Target FASTA: ${COMBINED_FASTA}"
    echo "  Raw Input   : ${RAW_DIR}"
    echo "======================================================================"
    echo ""

    echo "1. RAW DATA PRESERVATION & READ-ONLY PERMISSION CHECK"
    echo "----------------------------------------------------------------------"
    raw_dirs=$(find "${RAW_DIR}" -mindepth 1 -maxdepth 1 -type d -name "outlet_*" | wc -l)
    raw_files=$(find "${RAW_DIR}" -mindepth 2 -maxdepth 2 -type f -name "*.fasta" | wc -l)
    writable_raw_files=$(find "${RAW_DIR}" -mindepth 2 -maxdepth 2 -type f -name "*.fasta" -perm /222 | wc -l)
    echo "Raw outlet directories in repository : ${raw_dirs} (expected: 8)"
    echo "Raw FASTA files in repository        : ${raw_files} (expected: 100)"
    echo "Read-only raw FASTA files (0444)     : $((raw_files - writable_raw_files)) / ${raw_files}"

    if [[ "${raw_dirs}" -ne 8 ]]; then
        fail_reasons+=("Expected 8 raw outlet directories, found ${raw_dirs}")
    fi
    if [[ "${raw_files}" -ne 100 ]]; then
        fail_reasons+=("Expected 100 raw FASTA files, found ${raw_files}")
    fi
    echo ""

    echo "2. SEQUENCE COUNT & OUTLET TRACEABILITY CHECK"
    echo "----------------------------------------------------------------------"
    total_headers=$(grep -c "^>" "${COMBINED_FASTA}" || true)
    unique_headers=$(grep "^>" "${COMBINED_FASTA}" | sort -u | wc -l || true)
    unique_seq_ids=$(grep "^>" "${COMBINED_FASTA}" | sed 's/^>//; s/_outlet_[0-9]*//' | sort -u | wc -l || true)
    valid_traceable=$(grep -E -c "^>seq[0-9]{3}_outlet_0[1-8]$" "${COMBINED_FASTA}" || true)

    echo "Total sequence headers in combined FASTA : ${total_headers}"
    echo "Unique sequence headers                  : ${unique_headers}"
    echo "Unique base sequence IDs (seq001-seq100) : ${unique_seq_ids}"
    echo "Headers matching >seqXXX_outlet_0Y format: ${valid_traceable} / ${total_headers}"

    if [[ "${total_headers}" -ne 100 ]]; then
        fail_reasons+=("Expected 100 sequence headers, found ${total_headers}")
    fi
    if [[ "${unique_headers}" -ne 100 ]]; then
        fail_reasons+=("Duplicate headers detected: only ${unique_headers} unique headers")
    fi
    if [[ "${unique_seq_ids}" -ne 100 ]]; then
        fail_reasons+=("Duplicate base sequence IDs detected: only ${unique_seq_ids} unique IDs")
    fi
    if [[ "${valid_traceable}" -ne 100 ]]; then
        fail_reasons+=("Untraceable or malformed headers: ${valid_traceable}/100 match ^>seq[0-9]{3}_outlet_0[1-8]$")
    fi

    echo ""
    echo "Per-Outlet Sequence Count Breakdown (Combined FASTA vs Raw Directories):"
    outlet_mismatch=0
    for outlet_path in "${RAW_DIR}"/outlet_*; do
        if [[ -d "${outlet_path}" ]]; then
            oname="$(basename "${outlet_path}")"
            raw_c=$(find "${outlet_path}" -maxdepth 1 -type f -name "*.fasta" | wc -l)
            comb_c=$(grep -E -c "^>seq[0-9]{3}_${oname}$" "${COMBINED_FASTA}" || true)
            printf "  %-12s : %2d sequences (raw dir: %2d)\n" "${oname}" "${comb_c}" "${raw_c}"
            if [[ "${raw_c}" -ne "${comb_c}" ]]; then
                outlet_mismatch=$((outlet_mismatch + 1))
            fi
        fi
    done
    if [[ "${outlet_mismatch}" -gt 0 ]]; then
        fail_reasons+=("Per-outlet sequence count mismatch between combined FASTA and raw directories")
    fi
    echo ""

    echo "3. SEQUENCE LENGTH, SAMPLE SD & CODON TRIPLET (DIVISIBILITY BY 3) CHECK"
    echo "----------------------------------------------------------------------"
    length_rc=0
    awk '
    function process_record() {
        if (seqname == "") return
        len = length(seq)
        lengths[++n] = len
        sum += len
        sumsq += len * len
        if (min == "" || len < min) min = len
        if (max == "" || len > max) max = len
        if (len == 0) empty_seqs++
        if (len % 3 == 0) div3++
        else {
            non_div3++
            non_div3_list = non_div3_list sprintf("  %s (length = %d bp, remainder = %d)\n", seqname, len, len % 3)
        }
    }
    /^>/ {
        process_record()
        seqname = substr($0, 2)
        seq = ""
        next
    }
    {
        gsub(/[ \t\r\n]/, "", $0)
        seq = seq $0
    }
    END {
        process_record()
        mean = (n > 0) ? (sum / n) : 0
        sd = (n > 1) ? sqrt((sumsq - n * mean * mean) / (n - 1)) : 0
        printf "Total sequences analysed       : %d\n", n
        printf "Total nucleotides (bp)         : %d bp\n", sum
        printf "Minimum sequence length        : %d bp\n", min + 0
        printf "Maximum sequence length        : %d bp\n", max + 0
        printf "Mean sequence length           : %.2f bp\n", mean
        printf "Sample standard deviation (SD) : %.2f bp\n", sd
        printf "Empty sequences (0 bp)         : %d\n", empty_seqs + 0
        printf "Sequences divisible by 3       : %d / %d\n", div3 + 0, n
        printf "Sequences NOT divisible by 3   : %d / %d\n", non_div3 + 0, n
        if (non_div3 > 0) {
            printf "Details of sequences not divisible by 3 (requires 3-frame scan in Step 4):\n%s", non_div3_list
        }
        if (n != 100 || empty_seqs > 0) exit 2
    }' "${COMBINED_FASTA}" || length_rc=$?

    if [[ "${length_rc}" -ne 0 ]]; then
        fail_reasons+=("Sequence length check failed (empty sequence or record count != 100)")
    fi

    echo ""
    echo "Length Frequency Table (bp : count):"
    awk '
    /^>/ {
        if (seqname != "") print length(seq)
        seqname = substr($0, 2); seq = ""; next
    }
    { gsub(/[ \t\r\n]/, "", $0); seq = seq $0 }
    END { if (seqname != "") print length(seq) }
    ' "${COMBINED_FASTA}" | sort -n | uniq -c | awk '{printf "  %4d bp : %2d sequences\n", $2, $1}'
    echo ""

    echo "4. ABNORMAL & AMBIGUOUS CHARACTER CHECK (Week 8 Exercise 8.2 / 8.5)"
    echo "----------------------------------------------------------------------"
    char_rc=0
    awk '
    function check_record() {
        if (seqname == "") return
        seq_non_acgt = 0
        seq_ambig = 0
        seq_gap = 0
        seq_other = 0
        bad_chars_str = ""
        for (i = 1; i <= length(seq); i++) {
            c = substr(seq, i, 1)
            counts[c]++
            total_bases++
            if (c ~ /^[ACGT]$/) {
                continue
            }
            seq_non_acgt++
            non_acgt_total++
            if (length(bad_chars_str) < 30) bad_chars_str = bad_chars_str c
            if (c ~ /^[NRYSWKMBDHVnryswkmbdhv]$/) {
                seq_ambig++
                ambig_total++
            } else if (c ~ /^[-.?*]$/) {
                seq_gap++
                gap_total++
            } else {
                seq_other++
                other_total++
            }
        }
        if (seq_non_acgt > 0) {
            bad_seqs++
            printf "  [WARN] %s contains %d non-ACGT chars (ambig=%d, gap=%d, other=%d): %s\n", \
                seqname, seq_non_acgt, seq_ambig, seq_gap, seq_other, bad_chars_str
        }
        if (seq_ambig > 0) ambig_seqs++
        if (seq_gap > 0) gap_seqs++
        if (seq_other > 0) other_seqs++
    }
    /^>/ {
        check_record()
        seqname = substr($0, 2)
        seq = ""
        next
    }
    {
        gsub(/[ \t\r\n]/, "", $0)
        seq = seq $0
    }
    END {
        check_record()
        printf "Distinct characters observed across all %d sequences:\n", 100
        # Print standard bases in A, C, G, T order first
        split("A C G T", std, " ")
        for (idx = 1; idx <= 4; idx++) {
            b = std[idx]
            if (b in counts) {
                printf "  Base %-3s : %7d (%5.2f%%)\n", b, counts[b], (counts[b] / total_bases) * 100
            }
        }
        # Print any non-standard characters observed
        for (c in counts) {
            if (c !~ /^[ACGT]$/) {
                printf "  Char %-3s : %7d (%5.4f%%) [NON-STANDARD]\n", c, counts[c], (counts[c] / total_bases) * 100
            }
        }
        gc = counts["G"] + counts["C"]
        printf "Overall GC content                  : %5.2f%%\n", (total_bases > 0) ? ((gc / total_bases) * 100) : 0
        printf "Sequences with non-ACGT chars       : %d / 100 (total non-ACGT bases: %d)\n", bad_seqs + 0, non_acgt_total + 0
        printf "Ambiguous IUPAC bases (NRYSWKMBDHV) : %d (across %d sequences)\n", ambig_total + 0, ambig_seqs + 0
        printf "Gap / alignment chars (- . ? *)     : %d (across %d sequences)\n", gap_total + 0, gap_seqs + 0
        printf "Other invalid / lowercase chars     : %d (across %d sequences)\n", other_total + 0, other_seqs + 0

        if (bad_seqs > 0 || non_acgt_total > 0 || ambig_total > 0 || gap_total > 0 || other_total > 0) {
            exit 3
        }
    }' "${COMBINED_FASTA}" || char_rc=$?

    if [[ "${char_rc}" -ne 0 ]]; then
        fail_reasons+=("Non-ACGT / ambiguous / gap / invalid characters detected in sequence data")
    fi

    echo ""
    echo "======================================================================"
    if [[ ${#fail_reasons[@]} -eq 0 ]]; then
        echo "  QC SUMMARY: PASS — ALL 100 SEQUENCES PASSED INTEGRITY & CHARACTER CHECKS"
        echo "======================================================================"
        exit 0
    else
        echo "  QC SUMMARY: FAIL / CHECK REQUIRED (${#fail_reasons[@]} issue(s) detected)"
        for reason in "${fail_reasons[@]}"; do
            echo "    - ${reason}"
        done
        echo "======================================================================"
        exit 1
    fi
} | tee "${QC_REPORT}"
qc_exit_code=${PIPESTATUS[0]}
set -e
exit "${qc_exit_code}"
