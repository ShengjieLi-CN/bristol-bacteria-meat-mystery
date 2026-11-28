#!/usr/bin/env python3
"""
Script: 03_generate_sample_table_biopython.py
Course: BIOLM0052 Introduction to Bioinformatics (2026)
Task:   Day 1 - Build Sample Information Table & Sequence Statistics
Reference Courseware:
  - Week 7 Practical (Python_Week7_worksheet.html, Section 5.6):
    Codon dictionary construction (AAs, Base1, Base2, Base3) & translate_dna()
  - Week 8 Practical (Python2_worksheet.html, Exercise 6 & Exercise 8.1-8.3, 8.6):
    FASTA parsing, DNA sequence statistics (length, GC content %, ATG motif count,
    IUPAC ambiguous base count NRYSWKMBDHV), preliminary forward reading-frame
    translation scan, and exporting summary tables to CSV/TSV.
"""

import argparse
import csv
import glob
import hashlib
import math
import os
from collections import Counter, defaultdict

# Try importing Biopython (used in Week 8 Practical);
# fall back cleanly to Python standard library if running in a minimal environment.
try:
    from Bio import SeqIO
    from Bio.SeqUtils import gc_fraction
    HAS_BIOPYTHON = True
except ImportError:
    HAS_BIOPYTHON = False

# ==============================================================================
# 1. Standard Genetic Code Setup (directly from Week 7 Worksheet Section 5.6)
# ==============================================================================
AAs = [
    'F','F','L','L','S','S','S','S','Y','Y','*','*','C','C','*','W',
    'L','L','L','L','P','P','P','P','H','H','Q','Q','R','R','R','R',
    'I','I','I','M','T','T','T','T','N','N','K','K','S','S','R','R',
    'V','V','V','V','A','A','A','A','D','D','E','E','G','G','G','G'
]

Base1 = [
    'T','T','T','T','T','T','T','T','T','T','T','T','T','T','T','T',
    'C','C','C','C','C','C','C','C','C','C','C','C','C','C','C','C',
    'A','A','A','A','A','A','A','A','A','A','A','A','A','A','A','A',
    'G','G','G','G','G','G','G','G','G','G','G','G','G','G','G','G'
]

Base2 = [
    'T','T','T','T','C','C','C','C','A','A','A','A','G','G','G','G',
    'T','T','T','T','C','C','C','C','A','A','A','A','G','G','G','G',
    'T','T','T','T','C','C','C','C','A','A','A','A','G','G','G','G',
    'T','T','T','T','C','C','C','C','A','A','A','A','G','G','G','G'
]

Base3 = [
    'T','C','A','G','T','C','A','G','T','C','A','G','T','C','A','G',
    'T','C','A','G','T','C','A','G','T','C','A','G','T','C','A','G',
    'T','C','A','G','T','C','A','G','T','C','A','G','T','C','A','G',
    'T','C','A','G','T','C','A','G','T','C','A','G','T','C','A','G'
]

CODONS = {Base1[i] + Base2[i] + Base3[i]: AAs[i] for i in range(len(AAs))}

# Week 8 Exercise 8.2: IUPAC ambiguity codes
AMBIGUOUS_BASES = set("NRYSWKMBDHV")
STANDARD_BASES = set("ACGT")


def translate_dna(dna_sequence: str) -> str:
    """
    Week 7 Section 5.6 Bonus implementation:
    Translates a DNA sequence into an amino acid string using the standard codon table,
    ignoring any trailing partial codon (< 3 bases).
    """
    protein = []
    for i in range(0, len(dna_sequence), 3):
        codon = dna_sequence[i:i+3]
        if len(codon) == 3:
            protein.append(CODONS.get(codon, "X"))
    return "".join(protein)


def scan_longest_forward_stop_free_segment(dna_sequence: str):
    """
    Week 8 Exercise 8.3 preliminary scan method:
    Translates the sequence in all three forward reading frames (0, 1, 2),
    splits at stop codons ('*'), and returns (best_frame_1based, longest_stop_free_aa_len).
    Note: This is a preliminary Day 1 scan of stop-free translation segments across
    forward reading frames (+1, +2, +3); formal ORF boundary (start/stop codon) and
    strand evaluation is performed in Step 4 (Day 3).
    """
    best_len = 0
    best_frame = 1
    for frame in range(3):
        protein = translate_dna(dna_sequence[frame:])
        fragments = protein.split("*")
        longest_in_frame = max(fragments, key=len) if fragments else ""
        if len(longest_in_frame) > best_len:
            best_len = len(longest_in_frame)
            best_frame = frame + 1
    return best_frame, best_len


def parse_fasta_file(filepath: str):
    """Reads a single-record FASTA file and returns (header_id, header_desc, sequence)."""
    if HAS_BIOPYTHON:
        records = list(SeqIO.parse(filepath, "fasta"))
        if len(records) != 1:
            raise ValueError(f"Expected 1 record in {filepath}, found {len(records)}")
        rec = records[0]
        return rec.id, rec.description, str(rec.seq).upper()
    else:
        with open(filepath, "r", encoding="utf-8") as f:
            lines = [line.strip() for line in f if line.strip()]
        headers = [l for l in lines if l.startswith(">")]
        if len(headers) != 1:
            raise ValueError(f"Expected 1 header in {filepath}, found {len(headers)}")
        desc = headers[0][1:].strip()
        seq_id = desc.split()[0]
        seq = "".join(l for l in lines if not l.startswith(">"))
        return seq_id, desc, seq


def sha256_of_file(filepath: str) -> str:
    h = hashlib.sha256()
    with open(filepath, "rb") as f:
        while chunk := f.read(65536):
            h.update(chunk)
    return h.hexdigest()


def main():
    script_dir = os.path.dirname(os.path.abspath(__file__))
    root_dir = os.path.dirname(os.path.dirname(script_dir))

    parser = argparse.ArgumentParser(
        description="Generate 100-sequence sample information table and per-outlet summary statistics."
    )
    parser.add_argument(
        "--raw-dir",
        default=os.path.join(root_dir, "data", "raw", "sequences_by_outlet"),
        help="Path to raw sequences_by_outlet directory (default: data/raw/sequences_by_outlet)"
    )
    parser.add_argument(
        "--processed-dir",
        default=os.path.join(root_dir, "data", "processed", "sequences_with_outlet"),
        help="Path to processed single working directory (default: data/processed/sequences_with_outlet)"
    )
    parser.add_argument(
        "--results-dir",
        default=os.path.join(root_dir, "data", "processed"),
        help="Path to output directory for sample information tables (default: data/processed)"
    )
    args = parser.parse_args()

    orig_raw_dir = os.path.abspath(args.raw_dir)
    processed_single_dir = os.path.abspath(args.processed_dir)
    results_dir = os.path.abspath(args.results_dir)
    os.makedirs(results_dir, exist_ok=True)

    raw_files = sorted(glob.glob(os.path.join(orig_raw_dir, "outlet_*", "*.fasta")))
    if len(raw_files) != 100:
        raise RuntimeError(f"Expected 100 raw FASTA files in {orig_raw_dir}, found {len(raw_files)}")

    rows = []
    seq_hash_groups = defaultdict(list)

    for raw_path in raw_files:
        outlet_id = os.path.basename(os.path.dirname(raw_path))
        filename = os.path.basename(raw_path)
        raw_id, _, raw_seq = parse_fasta_file(raw_path)

        proc_path = os.path.join(processed_single_dir, filename)
        proc_id, proc_desc, proc_seq = parse_fasta_file(proc_path)

        if raw_seq != proc_seq:
            raise ValueError(f"Sequence mismatch between raw and processed for {filename}!")

        length_bp = len(proc_seq)
        base_counts = Counter(proc_seq)
        count_A = base_counts.get("A", 0)
        count_C = base_counts.get("C", 0)
        count_G = base_counts.get("G", 0)
        count_T = base_counts.get("T", 0)

        # Week 8 Exercise 8.2: GC content (%)
        if HAS_BIOPYTHON:
            gc_pct = gc_fraction(proc_seq) * 100.0
        else:
            gc_pct = ((count_G + count_C) / length_bp) * 100.0 if length_bp > 0 else 0.0

        # Week 8 Exercise 8.2: count ATG motif and ambiguous IUPAC bases
        atg_count = proc_seq.count("ATG")
        ambiguous_count = sum(1 for b in proc_seq if b in AMBIGUOUS_BASES)
        non_acgt_count = sum(1 for b in proc_seq if b not in STANDARD_BASES)

        # Week 8 Exercise 8.3: preliminary scan of longest forward stop-free segment
        best_frame, longest_stop_free_aa = scan_longest_forward_stop_free_segment(proc_seq)

        raw_sha256 = sha256_of_file(raw_path)
        seq_md5 = hashlib.md5(proc_seq.encode("utf-8")).hexdigest()[:10]
        seq_hash_groups[seq_md5].append(proc_id)

        qc_status = "PASS" if (non_acgt_count == 0 and ambiguous_count == 0 and length_bp > 0) else "CHECK"

        rows.append({
            "seq_id": raw_id,
            "outlet_id": outlet_id,
            "new_header": proc_id,
            "raw_file_path": f"sequences_by_outlet/{outlet_id}/{filename}",
            "processed_file_path": f"data/processed/sequences_with_outlet/{filename}",
            "length_bp": length_bp,
            "divisible_by_3": length_bp % 3 == 0,
            "gc_content_pct": round(gc_pct, 2),
            "count_A": count_A,
            "count_C": count_C,
            "count_G": count_G,
            "count_T": count_T,
            "atg_motif_count": atg_count,
            "ambiguous_bases_count": ambiguous_count,
            "non_acgt_chars_count": non_acgt_count,
            "best_forward_frame": f"+{best_frame}",
            "longest_forward_orf_aa": longest_stop_free_aa,
            "sequence_hash_10": seq_md5,
            "raw_file_sha256": raw_sha256,
            "qc_status": qc_status,
        })

    # Sort rows by seq_id (seq001 .. seq100) for the main sample info table
    rows_sorted = sorted(rows, key=lambda r: r["seq_id"])

    fieldnames = [
        "seq_id", "outlet_id", "new_header",
        "raw_file_path", "processed_file_path",
        "length_bp", "divisible_by_3", "gc_content_pct",
        "count_A", "count_C", "count_G", "count_T",
        "atg_motif_count", "ambiguous_bases_count", "non_acgt_chars_count",
        "best_forward_frame", "longest_forward_orf_aa",
        "sequence_hash_10", "raw_file_sha256", "qc_status"
    ]

    csv_path = os.path.join(results_dir, "sample_info_table.csv")
    tsv_path = os.path.join(results_dir, "sample_info_table.tsv")

    with open(csv_path, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows_sorted)

    with open(tsv_path, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows_sorted)

    # Generate Per-Outlet Summary Table
    outlet_groups = defaultdict(list)
    for r in rows_sorted:
        outlet_groups[r["outlet_id"]].append(r)

    outlet_summary_rows = []
    for outlet_id in sorted(outlet_groups.keys()):
        grp = outlet_groups[outlet_id]
        n = len(grp)
        lens = [r["length_bp"] for r in grp]
        gcs = [r["gc_content_pct"] for r in grp]
        orfs = [r["longest_forward_orf_aa"] for r in grp]

        mean_len = sum(lens) / n
        sd_len = math.sqrt(sum((x - mean_len) ** 2 for x in lens) / (n - 1)) if n > 1 else 0.0
        mean_gc = sum(gcs) / n
        sd_gc = math.sqrt(sum((x - mean_gc) ** 2 for x in gcs) / (n - 1)) if n > 1 else 0.0

        outlet_summary_rows.append({
            "outlet_id": outlet_id,
            "n_sequences": n,
            "min_length_bp": min(lens),
            "max_length_bp": max(lens),
            "mean_length_bp": round(mean_len, 2),
            "sd_length_bp": round(sd_len, 2),
            "min_gc_pct": round(min(gcs), 2),
            "max_gc_pct": round(max(gcs), 2),
            "mean_gc_pct": round(mean_gc, 2),
            "sd_gc_pct": round(sd_gc, 2),
            "n_divisible_by_3": sum(1 for r in grp if r["divisible_by_3"]),
            "total_ambiguous_bases": sum(r["ambiguous_bases_count"] for r in grp),
            "total_non_acgt_chars": sum(r["non_acgt_chars_count"] for r in grp),
            "min_longest_orf_aa": min(orfs),
            "max_longest_orf_aa": max(orfs),
            "sequence_ids": ";".join(r["seq_id"] for r in grp)
        })

    outlet_csv_path = os.path.join(results_dir, "outlet_summary_stats.csv")
    with open(outlet_csv_path, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(outlet_summary_rows[0].keys()))
        writer.writeheader()
        writer.writerows(outlet_summary_rows)

    all_lens = [r["length_bp"] for r in rows_sorted]
    overall_mean_len = sum(all_lens) / len(all_lens)
    overall_sd_len = math.sqrt(sum((x - overall_mean_len) ** 2 for x in all_lens) / (len(all_lens) - 1))

    print(f"Saved 100-sample information table to: {csv_path}")
    print(f"Saved 100-sample information table (TSV) to: {tsv_path}")
    print(f"Saved per-outlet summary statistics to: {outlet_csv_path}")
    print(f"Overall length mean ± sample SD (n-1): {overall_mean_len:.2f} ± {overall_sd_len:.2f} bp")
    print(f"Unique DNA sequence hashes across 100 samples: {len(seq_hash_groups)}")


if __name__ == "__main__":
    main()
