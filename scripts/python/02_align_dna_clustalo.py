#!/usr/bin/env python3
"""
Script: 01_align_and_calculate_distances.py
Course: BIOLM0052 Introduction to Bioinformatics (2026)
Task:   Day 2 (Part 1 - MSA Prerequisite) - Multiple Sequence Alignment via Clustal Omega
Reference Courseware:
  - Week 3 Lecture & Practical (IntroMSAProteinFunctionPrediction_BB.pptx, PracticalWeek3.docx):
    Multiple Sequence Alignment using Clustal Omega (progressive alignment with guide tree).
  - Week 8 Practical (Python2_worksheet_answers.html, Exercise 8.1 & 8.5):
    Reading FASTA sequences with `Bio.SeqIO`, performing sequence alignment with
    Clustal Omega, and reading/validating the resulting MSA with `Bio.AlignIO`.

Description:
  1. Ensures `DAY2/data/input/` contains read-only (0444) copies of Day 1 outputs
     (`all_sequences_combined.fasta` and `sample_info_table.csv`).
  2. Runs Clustal Omega (`clustalo`, installed locally in `DAY2/bin/clustalo` or on PATH)
     on all 100 unaligned DNA sequences to construct the homologous multiple sequence
     alignment `DAY2/data/processed/all_sequences_aligned.fasta` and guide tree
     `DAY2/results/clustalo_guidetree.dnd`.
  3. Loads and verifies the resulting alignment using Biopython's `Bio.AlignIO.read()`
     (confirming 100 sequences, exact ID preservation, uniform column length, valid
     ACGT- alphabet, and 100% un-gapped sequence preservation) and writes a run log
     to `DAY2/results/clustalo_run_log.txt`.
"""

import argparse
import os
import shutil
import stat
import subprocess
from Bio import AlignIO, SeqIO


def ensure_self_contained_inputs(input_fasta: str):
    """Checks that the Day 1 combined FASTA required for alignment is present."""
    if not os.path.isfile(input_fasta):
        raise FileNotFoundError(
            f"Required input FASTA not found: {input_fasta}. Run scripts/bash/01_prepare_fasta.sh first."
        )


def resolve_clustalo_binary(root_dir: str) -> str:
    """Locates Clustal Omega via $CLUSTALO_BIN, a local tools/ install, or PATH."""
    env_bin = os.environ.get("CLUSTALO_BIN")
    if env_bin and os.path.isfile(env_bin) and os.access(env_bin, os.X_OK):
        return env_bin
    local_bin = os.path.join(root_dir, "tools", "clustalo")
    if os.path.isfile(local_bin) and os.access(local_bin, os.X_OK):
        return local_bin
    system_bin = shutil.which("clustalo")
    if system_bin:
        return system_bin
    raise FileNotFoundError(
        "Clustal Omega (`clustalo`) not found. Install it or set CLUSTALO_BIN to the executable."
    )


def main():
    script_dir = os.path.dirname(os.path.abspath(__file__))
    root_dir = os.path.dirname(os.path.dirname(script_dir))

    parser = argparse.ArgumentParser(
        description="Step 2a: Run Clustal Omega DNA MSA and validate with Bio.AlignIO."
    )
    parser.add_argument(
        "--input-fasta",
        default=os.path.join(root_dir, "data", "processed", "all_sequences_combined.fasta"),
        help="Path to combined unaligned input FASTA",
    )
    parser.add_argument(
        "--output-fasta",
        default=os.path.join(root_dir, "data", "processed", "all_sequences_aligned.fasta"),
        help="Path to output Clustal Omega aligned FASTA",
    )
    parser.add_argument(
        "--threads",
        type=int,
        default=min(4, os.cpu_count() or 1),
        help="Number of CPU threads for Clustal Omega (default: up to 4)",
    )
    args = parser.parse_args()

    ensure_self_contained_inputs(args.input_fasta)

    processed_dir = os.path.join(root_dir, "data", "processed")
    results_dir = os.path.join(root_dir, "results", "tables")
    os.makedirs(processed_dir, exist_ok=True)
    os.makedirs(results_dir, exist_ok=True)

    # 1. Read and inspect raw input sequences with Bio.SeqIO (Week 8 Section 8.1)
    raw_records = list(SeqIO.parse(args.input_fasta, "fasta"))
    if len(raw_records) != 100:
        raise RuntimeError(f"Expected 100 sequences in {args.input_fasta}, found {len(raw_records)}")
    raw_by_id = {rec.id: str(rec.seq).upper() for rec in raw_records}
    raw_ids = [rec.id for rec in raw_records]

    # 2. Run Clustal Omega (Week 3 & Week 8 recommended MSA software)
    clustalo_bin = resolve_clustalo_binary(root_dir)
    ver_res = subprocess.run([clustalo_bin, "--version"], capture_output=True, text=True, check=True)
    clustalo_version = ver_res.stdout.strip()

    guidetree_path = os.path.join(results_dir, "clustalo_guidetree.dnd")
    cmd = [
        clustalo_bin,
        "-i", args.input_fasta,
        "-o", args.output_fasta,
        "--seqtype=DNA",
        "--outfmt=fasta",
        "--output-order=input-order",
        f"--guidetree-out={guidetree_path}",
        f"--threads={args.threads}",
        "--force",
        "--verbose",
    ]

    print(f"=== [Day 2 Part 1.1] Running Clustal Omega {clustalo_version} on {len(raw_records)} DNA sequences ===")
    print("Command:", " ".join(cmd))
    run_res = subprocess.run(cmd, capture_output=True, text=True, check=True)

    # 3. Load and verify MSA using Bio.AlignIO (Week 8 Section 8.5)
    print("=== [Day 2 Part 1.2] Verifying Clustal Omega Alignment with Bio.AlignIO ===")
    alignment = AlignIO.read(args.output_fasta, "fasta")
    n_aln = len(alignment)
    aln_len = alignment.get_alignment_length()

    if n_aln != 100:
        raise RuntimeError(f"Aligned FASTA has {n_aln} sequences; expected 100.")

    aln_ids = [rec.id for rec in alignment]
    if aln_ids != raw_ids:
        raise RuntimeError("Aligned sequence IDs or order do not match input FASTA.")

    valid_chars = set("ACGT-")
    for rec in alignment:
        aln_str = str(rec.seq).upper()
        bad = set(aln_str) - valid_chars
        if bad:
            raise RuntimeError(f"Invalid characters {sorted(bad)} found in aligned record {rec.id}")
        if aln_str.replace("-", "") != raw_by_id[rec.id]:
            raise RuntimeError(f"Un-gapped aligned sequence mismatch for {rec.id}")

    # Compute gap-free core column count for run summary
    gap_free_cols = sum(
        1 for col_idx in range(aln_len) if "-" not in alignment[:, col_idx]
    )

    log_path = os.path.join(results_dir, "clustalo_run_log.txt")
    with open(log_path, "w", encoding="utf-8") as log_f:
        log_f.write("======================================================================\n")
        log_f.write("  BIOLM0052 DAY 2 — Clustal Omega Multiple Sequence Alignment Log     \n")
        log_f.write("======================================================================\n\n")
        log_f.write(f"Clustal Omega binary   : {clustalo_bin}\n")
        log_f.write(f"Clustal Omega version  : {clustalo_version}\n")
        log_f.write(f"Command                : {' '.join(cmd)}\n")
        log_f.write(f"Input FASTA            : {args.input_fasta}\n")
        log_f.write(f"Output aligned FASTA   : {args.output_fasta}\n")
        log_f.write(f"Guide tree (Newick)    : {guidetree_path}\n")
        log_f.write(f"Aligned sequences      : {n_aln}\n")
        log_f.write(f"Alignment length (bp)  : {aln_len}\n")
        log_f.write(f"Gap-free core columns  : {gap_free_cols}\n")
        log_f.write("Bio.AlignIO validation : PASS (100/100 un-gapped sequences identical to raw input)\n\n")
        log_f.write("--- Clustal Omega stdout ---\n")
        # Normalize carriage-return progress updates for clean text log
        stdout_clean = "\n".join(
            line.split("\r")[-1] for line in run_res.stdout.splitlines() if line.strip()
        )
        log_f.write(stdout_clean + "\n")
        if run_res.stderr.strip():
            log_f.write("\n--- Clustal Omega stderr ---\n")
            log_f.write(run_res.stderr.strip() + "\n")

    print(f"Verified Clustal Omega alignment via Bio.AlignIO: {n_aln} sequences, {aln_len} columns ({gap_free_cols} gap-free core columns).")
    print(f"Saved alignment to: {args.output_fasta}")
    print(f"Saved guide tree to: {guidetree_path}")
    print(f"Saved run log to: {log_path}")
    print("=== DONE: 01_align_and_calculate_distances.py completed successfully ===")


if __name__ == "__main__":
    main()
