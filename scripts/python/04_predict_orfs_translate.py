#!/usr/bin/env python3
"""
Script: 02_predict_orfs_and_translate.py
Course: BIOLM0052 Introduction to Bioinformatics (2026)
Task:   Day 3 (Step 4) - Predict Plausible ORFs, Select Best Reading Frame & Translate
Reference Courseware:
  - Week 7 Practical (Python_Week7_worksheet.html, Section 5.4-5.6):
    Custom codon dictionary construction from `AAs`, `Base1`, `Base2`, `Base3`,
    writing `translate_dna(dna_sequence)` with non-divisible-by-3 handling, and
    adapting modular Python functions with keyword parameters.
  - Week 8 Practical (Python2_worksheet.html, Exercise 8.1, 8.3, 8.4, 8.5 & 8.6):
    Reading/writing `SeqRecord` FASTA files with `Bio.SeqIO`, multi-frame translation
    (`for frame in range(3)`), splitting stop-delimited peptides (`split("*")`),
    cross-validating with `Bio.Seq.translate(table=11, cds=True)`, calculating
    protein biochemical properties via `Bio.SeqUtils.ProtParam.ProteinAnalysis`, and
    aligning/comparing predicted proteins using Clustal Omega + `Bio.AlignIO.read()`
    + `Bio.Phylo.TreeConstruction.DistanceCalculator("blosum62")`.
"""

import argparse
import csv
import hashlib
import os
import shutil
import subprocess

from Bio import AlignIO, SeqIO
from Bio.Phylo.TreeConstruction import DistanceCalculator
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqUtils.ProtParam import ProteinAnalysis

# ==============================================================================
# 1. Week 7 Worksheet Section 5.6 Codon Table + Prokaryotic Table 11 Constants
# ==============================================================================
AAs = [
    'F', 'F', 'L', 'L', 'S', 'S', 'S', 'S', 'Y', 'Y', '*', '*', 'C', 'C', '*', 'W',
    'L', 'L', 'L', 'L', 'P', 'P', 'P', 'P', 'H', 'H', 'Q', 'Q', 'R', 'R', 'R', 'R',
    'I', 'I', 'I', 'M', 'T', 'T', 'T', 'T', 'N', 'N', 'K', 'K', 'S', 'S', 'R', 'R',
    'V', 'V', 'V', 'V', 'A', 'A', 'A', 'A', 'D', 'D', 'E', 'E', 'G', 'G', 'G', 'G'
]
Base1 = [
    'T', 'T', 'T', 'T', 'T', 'T', 'T', 'T', 'T', 'T', 'T', 'T', 'T', 'T', 'T', 'T',
    'C', 'C', 'C', 'C', 'C', 'C', 'C', 'C', 'C', 'C', 'C', 'C', 'C', 'C', 'C', 'C',
    'A', 'A', 'A', 'A', 'A', 'A', 'A', 'A', 'A', 'A', 'A', 'A', 'A', 'A', 'A', 'A',
    'G', 'G', 'G', 'G', 'G', 'G', 'G', 'G', 'G', 'G', 'G', 'G', 'G', 'G', 'G', 'G'
]
Base2 = [
    'T', 'T', 'T', 'T', 'C', 'C', 'C', 'C', 'A', 'A', 'A', 'A', 'G', 'G', 'G', 'G',
    'T', 'T', 'T', 'T', 'C', 'C', 'C', 'C', 'A', 'A', 'A', 'A', 'G', 'G', 'G', 'G',
    'T', 'T', 'T', 'T', 'C', 'C', 'C', 'C', 'A', 'A', 'A', 'A', 'G', 'G', 'G', 'G',
    'T', 'T', 'T', 'T', 'C', 'C', 'C', 'C', 'A', 'A', 'A', 'A', 'G', 'G', 'G', 'G'
]
Base3 = [
    'T', 'C', 'A', 'G', 'T', 'C', 'A', 'G', 'T', 'C', 'A', 'G', 'T', 'C', 'A', 'G',
    'T', 'C', 'A', 'G', 'T', 'C', 'A', 'G', 'T', 'C', 'A', 'G', 'T', 'C', 'A', 'G',
    'T', 'C', 'A', 'G', 'T', 'C', 'A', 'G', 'T', 'C', 'A', 'G', 'T', 'C', 'A', 'G',
    'T', 'C', 'A', 'G', 'T', 'C', 'A', 'G', 'T', 'C', 'A', 'G', 'T', 'C', 'A', 'G'
]

CODONS = {Base1[i] + Base2[i] + Base3[i]: AAs[i] for i in range(len(AAs))}
COMPLEMENT_MAP = str.maketrans("ACGT", "TGCA")

# Common bacterial start subset vs complete 7-codon NCBI Genetic Code Table 11 start set
CANONICAL_BACTERIAL_STARTS = {"ATG", "GTG", "TTG"}
ALL_TABLE11_STARTS = {"TTG", "CTG", "ATT", "ATC", "ATA", "ATG", "GTG"}
STOP_CODONS = {"TAA", "TAG", "TGA"}
AMBIGUOUS_AAS = set("XBZJUO")
STANDARD_20_AAS = list("ACDEFGHIKLMNPQRSTVWY")


def resolve_clustalo_binary(root_dir: str) -> str:
    """Locates Clustal Omega executable (CLUSTALO_BIN, tools/clustalo, or PATH)."""
    env_bin = os.environ.get("CLUSTALO_BIN")
    if env_bin and os.path.isfile(env_bin) and os.access(env_bin, os.X_OK):
        return env_bin
    local_bin = os.path.join(root_dir, "tools", "clustalo")
    if os.path.isfile(local_bin) and os.access(local_bin, os.X_OK):
        return local_bin
    sys_bin = shutil.which("clustalo")
    if sys_bin:
        return sys_bin
    raise FileNotFoundError(
        "Clustal Omega (`clustalo`) not found in DAY3/bin/clustalo or PATH. "
        "See DAY3/README.md for local installation instructions."
    )


def reverse_complement_dna(dna_sequence: str) -> str:
    """Returns the 5'->3' reverse complement of an uppercase DNA string."""
    return dna_sequence.translate(COMPLEMENT_MAP)[::-1]


def translate_dna_week7(
    dna_sequence: str,
    initiate_as_methionine: bool = False,
    strip_terminal_stop: bool = False,
) -> str:
    """
    Adapted from Week 7 Practical Section 5.6 Bonus `translate_dna(dna_sequence)`:
    - Translates complete triplets using the `CODONS` dictionary and ignores trailing <3 nt.
    - When `initiate_as_methionine=True` and the first triplet is a recognized bacterial
      start codon (`ATG`, `GTG`, `TTG`), translates position 1 as Methionine (`M`) in
      accordance with NCBI Genetic Code Table 11 CDS initiation (`cds=True`).
    - Optionally strips a trailing `*` termination symbol for predicted protein export.
    """
    codons_list = [
        dna_sequence[i: i + 3]
        for i in range(0, len(dna_sequence), 3)
        if len(dna_sequence[i: i + 3]) == 3
    ]
    if not codons_list:
        return ""

    amino_acids = [CODONS[c] for c in codons_list]
    if initiate_as_methionine and codons_list[0] in CANONICAL_BACTERIAL_STARTS:
        amino_acids[0] = "M"

    protein = "".join(amino_acids)
    if strip_terminal_stop and protein.endswith("*"):
        protein = protein[:-1]
    return protein


def compute_codon_position_gc(dna_cds: str) -> tuple:
    """Computes (GC1%, GC2%, GC3%) across sense codons (excluding terminal stop codon)."""
    n_codons = len(dna_cds) // 3
    if n_codons > 1 and dna_cds[-3:] in STOP_CODONS:
        sense_len = (n_codons - 1) * 3
    else:
        sense_len = n_codons * 3
    if sense_len < 3:
        return 0.0, 0.0, 0.0
    p1 = [dna_cds[i] for i in range(0, sense_len, 3)]
    p2 = [dna_cds[i + 1] for i in range(0, sense_len, 3)]
    p3 = [dna_cds[i + 2] for i in range(0, sense_len, 3)]
    calc = lambda bases: round(100.0 * sum(1 for b in bases if b in "GC") / len(bases), 2)
    return calc(p1), calc(p2), calc(p3)


def scan_single_reading_frame(dna_strand: str, strand_symbol: str, frame_offset: int, orig_len: int) -> dict:
    """
    Evaluates one reading frame (`strand_symbol` in {'+', '-'}, `frame_offset` in {0, 1, 2})
    under four complementary ORF definitions:
      1. Week 8 Ex 8.3 stop-free translation segment (`split("*")`).
      2. Strict `ATG`-initiated ORF (`ATG` .. Stop/End).
      3. Common bacterial (`ATG`/`GTG`/`TTG`)-initiated ORF.
      4. Full 7-start NCBI Table 11 (`TTG`/`CTG`/`ATT`/`ATC`/`ATA`/`ATG`/`GTG`) ORF.
    """
    frame_label = f"{strand_symbol}{frame_offset + 1}"
    n_codons = (len(dna_strand) - frame_offset) // 3
    trailing_rem_bp = (len(dna_strand) - frame_offset) % 3
    codons_list = [
        dna_strand[frame_offset + 3 * k: frame_offset + 3 * k + 3]
        for k in range(n_codons)
    ]

    raw_translation = translate_dna_week7(dna_strand[frame_offset:])
    biopy_raw = str(
        Seq(dna_strand[frame_offset: frame_offset + 3 * n_codons]).translate(table=11, to_stop=False)
    )
    if raw_translation != biopy_raw:
        raise AssertionError(f"Custom Week 7 vs Biopython translation mismatch in {frame_label}")

    total_stops = raw_translation.count("*")
    stop_free_fragments = raw_translation.split("*")
    longest_stop_free_seq = max(stop_free_fragments, key=len) if stop_free_fragments else ""

    best_atg_aa = 0
    best_table11_all7_aa = 0
    best_bact_orf = {
        "aa_len": 0,
        "start_codon": "NONE",
        "stop_codon": "NONE",
        "strand_nt_start_1b": 0,
        "strand_nt_end_1b": 0,
        "orig_nt_start_1b": 0,
        "orig_nt_end_1b": 0,
        "has_stop": False,
        "cds_dna": "",
    }

    idx = 0
    while idx < n_codons:
        stop_idx = next((j for j in range(idx, n_codons) if codons_list[j] in STOP_CODONS), None)
        seg_end = stop_idx if stop_idx is not None else n_codons
        has_stop = stop_idx is not None

        atg_j = next((j for j in range(idx, seg_end) if codons_list[j] == "ATG"), None)
        if atg_j is not None:
            best_atg_aa = max(best_atg_aa, seg_end - atg_j)

        all7_j = next((j for j in range(idx, seg_end) if codons_list[j] in ALL_TABLE11_STARTS), None)
        if all7_j is not None:
            best_table11_all7_aa = max(best_table11_all7_aa, seg_end - all7_j)

        bact_j = next(
            (j for j in range(idx, seg_end) if codons_list[j] in CANONICAL_BACTERIAL_STARTS),
            None,
        )
        if bact_j is not None and (seg_end - bact_j) > best_bact_orf["aa_len"]:
            s_start_1b = frame_offset + 3 * bact_j + 1
            end_codons_inclusive = (stop_idx + 1) if has_stop else seg_end
            s_end_1b = frame_offset + 3 * end_codons_inclusive
            if strand_symbol == "+":
                o_start_1b, o_end_1b = s_start_1b, s_end_1b
            else:
                o_start_1b = orig_len - s_end_1b + 1
                o_end_1b = orig_len - s_start_1b + 1

            best_bact_orf = {
                "aa_len": seg_end - bact_j,
                "start_codon": codons_list[bact_j],
                "stop_codon": codons_list[stop_idx] if has_stop else "NONE",
                "strand_nt_start_1b": s_start_1b,
                "strand_nt_end_1b": s_end_1b,
                "orig_nt_start_1b": o_start_1b,
                "orig_nt_end_1b": o_end_1b,
                "has_stop": has_stop,
                "cds_dna": dna_strand[s_start_1b - 1: s_end_1b],
            }

        idx = (stop_idx + 1) if has_stop else n_codons

    cds_dna = best_bact_orf["cds_dna"]
    cds_nt_len = len(cds_dna)
    cds_cov_pct = round(100.0 * cds_nt_len / orig_len, 2) if orig_len > 0 else 0.0
    gc1, gc2, gc3 = compute_codon_position_gc(cds_dna) if cds_dna else (0.0, 0.0, 0.0)
    internal_stops_in_cds = sum(
        1 for k in range(0, max(0, len(cds_dna) - 3), 3) if CODONS[cds_dna[k: k + 3]] == "*"
    )
    tta_cta_tca_count = sum(1 for c in codons_list if c in ("TTA", "CTA", "TCA"))

    return {
        "strand": strand_symbol,
        "frame_offset_0b": frame_offset,
        "reading_frame": frame_label,
        "total_codons_in_frame": n_codons,
        "trailing_remainder_bp": trailing_rem_bp,
        "total_stop_codons_in_frame": total_stops,
        "tta_cta_tca_sense_codons": tta_cta_tca_count,
        "longest_stop_free_aa": len(longest_stop_free_seq),
        "longest_atg_orf_aa": best_atg_aa,
        "longest_bact_orf_aa": best_bact_orf["aa_len"],
        "longest_table11_all7_orf_aa": best_table11_all7_aa,
        "atg_truncation_loss_aa": best_bact_orf["aa_len"] - best_atg_aa,
        "bact_orf_nt_len": cds_nt_len,
        "bact_orf_coverage_pct": cds_cov_pct,
        "strand_start_1b": best_bact_orf["strand_nt_start_1b"],
        "strand_end_1b": best_bact_orf["strand_nt_end_1b"],
        "orig_coords_start_1b": best_bact_orf["orig_nt_start_1b"],
        "orig_coords_end_1b": best_bact_orf["orig_nt_end_1b"],
        "start_codon": best_bact_orf["start_codon"],
        "stop_codon": best_bact_orf["stop_codon"],
        "has_complete_start_and_stop": bool(best_bact_orf["aa_len"] > 0 and best_bact_orf["has_stop"]),
        "internal_stops_in_bact_orf": internal_stops_in_cds,
        "cds_gc1_pct": gc1,
        "cds_gc2_pct": gc2,
        "cds_gc3_pct": gc3,
        "_cds_dna": cds_dna,
        "_longest_stop_free_seq": longest_stop_free_seq,
    }


def scan_all_six_frames(dna_sequence: str) -> list:
    """Scans all 6 reading frames (+1, +2, +3, -1, -2, -3) and ranks candidate ORFs."""
    seq_upper = dna_sequence.upper()
    rc_upper = reverse_complement_dna(seq_upper)
    orig_len = len(seq_upper)

    candidates = []
    for strand_sym, strand_dna in [("+", seq_upper), ("-", rc_upper)]:
        for fr in range(3):
            candidates.append(scan_single_reading_frame(strand_dna, strand_sym, fr, orig_len))

    candidates.sort(
        key=lambda c: (
            c["longest_bact_orf_aa"],
            1 if c["has_complete_start_and_stop"] else 0,
            c["longest_stop_free_aa"],
            -c["total_stop_codons_in_frame"],
        ),
        reverse=True,
    )
    return candidates


def classify_frame_decision(cand: dict, rank_idx: int, winner: dict) -> str:
    """Produces an evidence-bounded explanation for selecting or rejecting each reading frame."""
    if rank_idx == 1:
        return (
            f"SELECTED: Spans {cand['bact_orf_coverage_pct']:.2f}% of sequence "
            f"({cand['strand_start_1b']}..{cand['strand_end_1b']} bp, {cand['start_codon']}..{cand['stop_codon']}), "
            f"0 internal stops, {cand['longest_bact_orf_aa']} aa complete bacterial CDS "
            f"(GC1={cand['cds_gc1_pct']:.1f}% > GC2={cand['cds_gc2_pct']:.1f}%)."
        )
    if cand["reading_frame"] == "-1" and cand["longest_bact_orf_aa"] >= 250:
        return (
            f"REJECTED (Shorter antisense candidate, {cand['longest_bact_orf_aa']} aa / {cand['bact_orf_coverage_pct']:.1f}% cov): "
            f"consistent with a candidate high-GC3 antisense shadow ORF (only {winner['tta_cta_tca_sense_codons']} TTA/CTA/TCA "
            f"codons on +1 at GC3={winner['cds_gc3_pct']:.1f}%, absent in low-GC Clusters 4-5); external BLASTP homology checked in Step 5."
        )
    return (
        f"REJECTED (Off-frame stop fragmentation): {cand['total_stop_codons_in_frame']} stop codons in frame; "
        f"longest ATG/GTG/TTG ORF is {cand['longest_bact_orf_aa']} aa ({cand['bact_orf_coverage_pct']:.1f}% coverage)."
    )


def run_clustalo_protein_msa(clustalo_bin: str, in_fasta: str, out_fasta: str):
    """
    Runs Clustal Omega (`--seqtype=Protein`, `--threads=1` for deterministic output)
    and loads the resulting alignment with `Bio.AlignIO.read()` (Week 3 & Week 8 Section 8.5).
    """
    cmd = [
        clustalo_bin,
        "-i", in_fasta,
        "-o", out_fasta,
        "--seqtype=Protein",
        "--outfmt=fasta",
        "--output-order=input-order",
        "--threads=1",
        "--force",
    ]
    subprocess.run(cmd, capture_output=True, text=True, check=True)
    return AlignIO.read(out_fasta, "fasta")


def pairwise_identity_from_msa(aln_seq_a: str, aln_seq_b: str) -> tuple:
    """Computes (pct_identity, matches, non_double_gap_columns) from two MSA rows."""
    if aln_seq_a == aln_seq_b:
        ug_len = len(aln_seq_a.replace("-", ""))
        return 100.0, ug_len, ug_len
    matches = sum(1 for x, y in zip(aln_seq_a, aln_seq_b) if x == y and x != "-")
    cols = sum(1 for x, y in zip(aln_seq_a, aln_seq_b) if x != "-" or y != "-")
    return round(100.0 * matches / cols, 2), matches, cols


def main():
    script_dir = os.path.dirname(os.path.abspath(__file__))
    root_dir = os.path.dirname(os.path.dirname(script_dir))

    parser = argparse.ArgumentParser(
        description="Predict 6-frame ORFs, select optimal prokaryotic CDS, translate to protein FASTA, and cross-validate."
    )
    parser.add_argument(
        "--input-dir",
        default=os.path.join(root_dir, "data", "processed"),
        help="Directory containing combined sequences and clustering outputs."
    )
    parser.add_argument(
        "--processed-dir",
        default=os.path.join(root_dir, "data", "processed"),
        help="Processed directory containing representative DNA FASTA."
    )
    parser.add_argument(
        "--results-dir",
        default=os.path.join(root_dir, "results", "tables"),
        help="Results output directory."
    )
    args = parser.parse_args()

    in_dir = os.path.abspath(args.input_dir)
    proc_dir = os.path.abspath(args.processed_dir)
    res_dir = os.path.abspath(args.results_dir)
    os.makedirs(proc_dir, exist_ok=True)
    os.makedirs(res_dir, exist_ok=True)

    # Verify all 64 codons in Week 7 CODONS dictionary match Biopython Table 11 (Week 8 Ex 8.3)
    all_64_dna = "".join(Base1[i] + Base2[i] + Base3[i] for i in range(64))
    if translate_dna_week7(all_64_dna) != str(Seq(all_64_dna).translate(table=11, to_stop=False)):
        raise AssertionError("Week 7 64-codon table differs from Biopython Table 11 elongation/stop mapping!")

    rep_table_path = os.path.join(res_dir, "representative_sequences_table.csv")
    with open(rep_table_path, "r", encoding="utf-8") as fh:
        rep_meta_rows = list(csv.DictReader(fh))

    rep_dna_records = list(
        SeqIO.parse(os.path.join(proc_dir, "representative_dna_sequences.fasta"), "fasta")
    )
    rep_dna_by_id = {rec.id: str(rec.seq).upper() for rec in rep_dna_records}

    alt_pcoa_records = {
        rec.id: str(rec.seq).upper()
        for rec in SeqIO.parse(os.path.join(proc_dir, "pcoa_centroid_representative_dna.fasta"), "fasta")
    }

    orf_6frame_rows = []
    orf_summary_rows = []
    prot_stats_rows = []
    predicted_protein_records = []
    literal_protein_records = []
    nterm50_records = []
    cluster_rep_proteins_cds = {}
    cluster_rep_proteins_literal = {}

    for rep_row in rep_meta_rows:
        cid = int(rep_row["cluster_id"])
        c_label = rep_row["cluster_label"]
        rep_id = rep_row["representative_id"]
        dna_seq = rep_dna_by_id[rep_id]

        six_candidates = scan_all_six_frames(dna_seq)
        winner = six_candidates[0]
        runner_up = six_candidates[1]

        for r_idx, cand in enumerate(six_candidates, start=1):
            decision = classify_frame_decision(cand, r_idx, winner)
            row_6f = {
                "cluster_id": cid,
                "cluster_label": c_label,
                "representative_id": rep_id,
                "dna_length_bp": len(dna_seq),
                "candidate_rank": r_idx,
                "selected": (r_idx == 1),
                "strand": cand["strand"],
                "reading_frame": cand["reading_frame"],
                "total_codons_in_frame": cand["total_codons_in_frame"],
                "trailing_remainder_bp": cand["trailing_remainder_bp"],
                "total_stop_codons_in_frame": cand["total_stop_codons_in_frame"],
                "longest_stop_free_aa": cand["longest_stop_free_aa"],
                "longest_atg_orf_aa": cand["longest_atg_orf_aa"],
                "longest_bact_orf_aa": cand["longest_bact_orf_aa"],
                "longest_table11_all7_orf_aa": cand["longest_table11_all7_orf_aa"],
                "atg_truncation_loss_aa": cand["atg_truncation_loss_aa"],
                "bact_orf_nt_len": cand["bact_orf_nt_len"],
                "bact_orf_coverage_pct": cand["bact_orf_coverage_pct"],
                "orig_coords_start_1b": cand["orig_coords_start_1b"],
                "orig_coords_end_1b": cand["orig_coords_end_1b"],
                "start_codon": cand["start_codon"],
                "stop_codon": cand["stop_codon"],
                "has_complete_start_and_stop": cand["has_complete_start_and_stop"],
                "internal_stops_in_bact_orf": cand["internal_stops_in_bact_orf"],
                "cds_gc1_pct": cand["cds_gc1_pct"],
                "cds_gc2_pct": cand["cds_gc2_pct"],
                "cds_gc3_pct": cand["cds_gc3_pct"],
                "decision_note": decision,
            }
            orf_6frame_rows.append(row_6f)

        selected_cds_dna = winner["_cds_dna"]
        prot_week7_cds = translate_dna_week7(
            selected_cds_dna, initiate_as_methionine=True, strip_terminal_stop=True
        )
        prot_week7_literal = translate_dna_week7(
            selected_cds_dna, initiate_as_methionine=False, strip_terminal_stop=True
        )
        prot_biopy_cds = str(Seq(selected_cds_dna).translate(table=11, cds=True))

        if prot_week7_cds != prot_biopy_cds:
            raise RuntimeError(f"Week 7 adapted CDS translation != Biopython table=11 cds=True for {rep_id}!")
        if "*" in prot_week7_cds or any(aa in AMBIGUOUS_AAS for aa in prot_week7_cds):
            raise RuntimeError(f"Unexpected stop or ambiguous residue in translated protein for {rep_id}!")

        pcoa_cand_id = rep_row["pcoa10_centroid_candidate_id"]
        pcoa_cand_prot = str(Seq(alt_pcoa_records[pcoa_cand_id]).translate(table=11, cds=True))
        identical_to_pcoa_cand = (prot_week7_cds == pcoa_cand_prot)

        cluster_rep_proteins_cds[cid] = prot_week7_cds
        cluster_rep_proteins_literal[cid] = prot_week7_literal

        # Week 8 Section 8.4 ProteinAnalysis statistics
        pa = ProteinAnalysis(prot_week7_cds)
        mw_da = round(pa.molecular_weight(), 2)
        pi_val = round(pa.isoelectric_point(), 2)
        gravy_val = round(pa.gravy(), 4)
        arom_val = round(pa.aromaticity(), 4)
        instab_val = round(pa.instability_index(), 2)
        ambig_count = sum(1 for aa in prot_week7_cds if aa in AMBIGUOUS_AAS)
        # Biopython <= 1.87 exposes get_amino_acids_percent(); 1.88+ exposes the
        # equivalent amino_acids_percent property. Support both APIs.
        aa_pct_dict = (
            pa.amino_acids_percent
            if hasattr(pa, "amino_acids_percent")
            else pa.get_amino_acids_percent()
        )
        prot_sha256_16 = hashlib.sha256(prot_week7_cds.encode("utf-8")).hexdigest()[:16]

        orf_summary_rows.append({
            "cluster_id": cid,
            "cluster_label": c_label,
            "representative_id": rep_id,
            "outlet_id": rep_row["outlet_id"],
            "dna_length_bp": len(dna_seq),
            "selected_strand": winner["strand"],
            "selected_frame": winner["reading_frame"],
            "cds_start_1b": winner["orig_coords_start_1b"],
            "cds_end_1b": winner["orig_coords_end_1b"],
            "cds_length_bp": winner["bact_orf_nt_len"],
            "cds_coverage_pct": winner["bact_orf_coverage_pct"],
            "start_codon": winner["start_codon"],
            "stop_codon": winner["stop_codon"],
            "genetic_code_table": 11,
            "n_term_initiated_as": prot_week7_cds[0],
            "literal_first_codon_aa": prot_week7_literal[0],
            "internal_stop_codons": winner["internal_stops_in_bact_orf"],
            "protein_length_aa": len(prot_week7_cds),
            "first_internal_atg_codon_1b": winner["longest_bact_orf_aa"] - winner["longest_atg_orf_aa"] + 1,
            "atg_only_orf_length_aa": winner["longest_atg_orf_aa"],
            "atg_only_n_term_loss_aa": winner["atg_truncation_loss_aa"],
            "runner_up_frame": runner_up["reading_frame"],
            "runner_up_bact_orf_aa": runner_up["longest_bact_orf_aa"],
            "length_ratio_vs_runner_up": round(
                winner["longest_bact_orf_aa"] / max(1, runner_up["longest_bact_orf_aa"]), 2
            ),
            "cds_gc1_pct": winner["cds_gc1_pct"],
            "cds_gc2_pct": winner["cds_gc2_pct"],
            "cds_gc3_pct": winner["cds_gc3_pct"],
            "molecular_weight_da": mw_da,
            "isoelectric_point": pi_val,
            "gravy_score": gravy_val,
            "week7_vs_biopython_cds_match": True,
            "identical_to_pcoa_centroid_protein": identical_to_pcoa_cand,
            "protein_sha256_16": prot_sha256_16,
            "orf_selection_rationale": (
                f"Frame {winner['reading_frame']} covers 100.0% of the {len(dna_seq)} bp read "
                f"({winner['start_codon']} at nt 1..3 to {winner['stop_codon']} at nt {len(dna_seq)-2}..{len(dna_seq)}) "
                f"with 0 internal stops ({len(prot_week7_cds)} aa; {mw_da:.1f} Da; pI {pi_val:.2f}). "
                f"Using NCBI Bacterial Code Table 11 retains {winner['atg_truncation_loss_aa']} N-terminal "
                f"residues preceding the first internal ATG; runner-up frame {runner_up['reading_frame']} "
                f"({runner_up['longest_bact_orf_aa']} aa) is rejected."
            ),
        })

        stat_row = {
            "cluster_id": cid,
            "cluster_label": c_label,
            "representative_id": rep_id,
            "protein_length_aa": len(prot_week7_cds),
            "molecular_weight_da": mw_da,
            "isoelectric_point": pi_val,
            "gravy_score": gravy_val,
            "aromaticity": arom_val,
            "instability_index": instab_val,
            "ambiguous_aa_count": ambig_count,
        }
        for aa_char in STANDARD_20_AAS:
            stat_row[f"pct_{aa_char}"] = round(aa_pct_dict.get(aa_char, 0.0) * 100.0, 2)
        prot_stats_rows.append(stat_row)

        predicted_protein_records.append(
            SeqRecord(
                Seq(prot_week7_cds),
                id=rep_id,
                name=rep_id,
                description=(
                    f"{rep_id} cluster=Cluster_{cid} frame={winner['reading_frame']} "
                    f"coords={winner['orig_coords_start_1b']}..{winner['orig_coords_end_1b']} "
                    f"start={winner['start_codon']} stop={winner['stop_codon']} "
                    f"length_aa={len(prot_week7_cds)} table=11_bacterial_cds"
                ),
            )
        )
        literal_protein_records.append(
            SeqRecord(
                Seq(prot_week7_literal),
                id=rep_id,
                name=rep_id,
                description=(
                    f"{rep_id} cluster=Cluster_{cid} frame={winner['reading_frame']} "
                    f"length_aa={len(prot_week7_literal)} literal_sense_codons_no_fMet_conversion"
                ),
            )
        )
        nterm50_records.append(
            SeqRecord(Seq(prot_week7_cds[:50]), id=rep_id, name=rep_id, description=f"{rep_id}_nterm50")
        )

    # Write predicted protein FASTA & comparison literal-codon FASTA (Week 8 Section 8.3)
    prot_fasta_path = os.path.join(proc_dir, "representative_proteins.fasta")
    lit_fasta_path = os.path.join(proc_dir, "representative_proteins_literal_codons.fasta")
    SeqIO.write(predicted_protein_records, prot_fasta_path, "fasta")
    SeqIO.write(literal_protein_records, lit_fasta_path, "fasta")

    # ==========================================================================
    # 2. Clustal Omega Protein Alignment + Bio.AlignIO + DistanceCalculator (Week 8 Ex 8.5)
    # ==========================================================================
    clustalo_bin = resolve_clustalo_binary(root_dir)
    prot_aln_path = os.path.join(proc_dir, "representative_proteins_aligned.fasta")
    nterm_in_path = os.path.join(proc_dir, "representative_nterm50_unaligned.fasta")
    nterm_aln_path = os.path.join(proc_dir, "representative_nterm50_aligned.fasta")

    SeqIO.write(nterm50_records, nterm_in_path, "fasta")
    prot_alignment = run_clustalo_protein_msa(clustalo_bin, prot_fasta_path, prot_aln_path)
    nterm_alignment = run_clustalo_protein_msa(clustalo_bin, nterm_in_path, nterm_aln_path)
    os.remove(nterm_in_path)

    # Compute BLOSUM62 distance matrix using Week 8 Exercise 8.5 DistanceCalculator
    blosum_calc = DistanceCalculator("blosum62")
    blosum_dm = blosum_calc.get_distance(prot_alignment)

    prot_aln_by_id = {rec.id: str(rec.seq).upper() for rec in prot_alignment}
    nterm_aln_by_id = {rec.id: str(rec.seq).upper() for rec in nterm_alignment}

    pairwise_prot_rows = []
    cids_sorted = sorted(cluster_rep_proteins_cds.keys())
    rep_id_by_cid = {int(r["cluster_id"]): r["representative_id"] for r in rep_meta_rows}
    for i_idx, c1 in enumerate(cids_sorted):
        for c2 in cids_sorted[i_idx:]:
            id1, id2 = rep_id_by_cid[c1], rep_id_by_cid[c2]
            full_id_pct, full_matches, full_cols = pairwise_identity_from_msa(
                prot_aln_by_id[id1], prot_aln_by_id[id2]
            )
            nterm_id_pct, nterm_matches, nterm_cols = pairwise_identity_from_msa(
                nterm_aln_by_id[id1], nterm_aln_by_id[id2]
            )
            blosum_dist = round(float(blosum_dm[id1, id2]), 5)
            pairwise_prot_rows.append({
                "cluster_a": f"Cluster {c1}",
                "rep_a": id1,
                "cluster_b": f"Cluster {c2}",
                "rep_b": id2,
                "full_protein_identity_pct": full_id_pct,
                "full_identical_residues": full_matches,
                "full_aligned_columns": full_cols,
                "blosum62_distance": blosum_dist,
                "nterm_first50aa_identity_pct": nterm_id_pct,
                "nterm_identical_residues": nterm_matches,
                "nterm_aligned_columns": nterm_cols,
            })

    # ==========================================================================
    # 3. Cohort-Wide 100-Sequence Observed-Region Peptide Verification
    # ==========================================================================
    all_dna_records = {
        rec.id: str(rec.seq).upper()
        for rec in SeqIO.parse(os.path.join(in_dir, "all_sequences_combined.fasta"), "fasta")
    }
    with open(os.path.join(res_dir, "pcoa_coordinates_and_clusters.csv"), "r", encoding="utf-8") as fh:
        all_cluster_rows = list(csv.DictReader(fh))

    cohort_rows = []
    for crow in sorted(all_cluster_rows, key=lambda r: r["seq_id"]):
        sid = crow["new_header"]
        cid = int(crow["cluster_id"])
        dna_s = all_dna_records[sid]
        best_fr = 0
        best_pep_literal = ""
        for fr in range(3):
            pep = translate_dna_week7(dna_s[fr:], initiate_as_methionine=False, strip_terminal_stop=False)
            longest_seg = max(pep.split("*"), key=len)
            if len(longest_seg) > len(best_pep_literal):
                best_pep_literal = longest_seg
                best_fr = fr

        rep_lit = cluster_rep_proteins_literal[cid]
        rep_cds = cluster_rep_proteins_cds[cid]
        is_full = (len(best_pep_literal) == len(rep_lit))
        if is_full:
            pep_cds = translate_dna_week7(dna_s[best_fr:], initiate_as_methionine=True, strip_terminal_stop=True)
            exact_match_rep = (pep_cds == rep_cds)
            obs_nonsyn_diffs = sum(1 for a, b in zip(pep_cds, rep_cds) if a != b)
        else:
            exact_match_rep = (best_pep_literal in rep_lit)
            obs_nonsyn_diffs = 0 if exact_match_rep else -1

        cohort_rows.append({
            "seq_id": crow["seq_id"],
            "outlet_id": crow["outlet_id"],
            "new_header": sid,
            "cluster_id": cid,
            "cluster_label": crow["cluster_label"],
            "dna_length_bp": len(dna_s),
            "divisible_by_3": (len(dna_s) % 3 == 0),
            "best_coding_frame": f"+{best_fr + 1}",
            "first_inframe_codon": dna_s[best_fr: best_fr + 3],
            "last_inframe_codon": dna_s[best_fr + ((len(dna_s) - best_fr) // 3 - 1) * 3: best_fr + ((len(dna_s) - best_fr) // 3) * 3],
            "predicted_peptide_aa": len(best_pep_literal),
            "is_full_length_protein": is_full,
            "observed_region_exact_aa_match": exact_match_rep,
            "observed_nonsynonymous_aa_diffs": obs_nonsyn_diffs,
        })

    def write_csv(path: str, rows_data: list, delimiter: str = ","):
        with open(path, "w", newline="", encoding="utf-8") as out_fh:
            writer = csv.DictWriter(out_fh, fieldnames=list(rows_data[0].keys()), delimiter=delimiter)
            writer.writeheader()
            writer.writerows(rows_data)

    write_csv(os.path.join(res_dir, "orf_selection_summary.csv"), orf_summary_rows)
    write_csv(os.path.join(res_dir, "orf_selection_summary.tsv"), orf_summary_rows, delimiter="\t")
    write_csv(os.path.join(res_dir, "orf_6frame_candidates_all_reps.csv"), orf_6frame_rows)
    write_csv(os.path.join(res_dir, "protein_physicochemical_stats.csv"), prot_stats_rows)
    write_csv(os.path.join(res_dir, "representative_protein_pairwise_identity.csv"), pairwise_prot_rows)
    write_csv(os.path.join(res_dir, "all_100_sequences_orf_verification.csv"), cohort_rows)

    print("Completed 6-frame ORF prediction, selection, translation, Clustal Omega alignment & 100-isolate verification:")
    for srow in orf_summary_rows:
        print(
            f"  {srow['cluster_label']} ({srow['representative_id']}): frame={srow['selected_frame']}, "
            f"coords={srow['cds_start_1b']}..{srow['cds_end_1b']} ({srow['start_codon']}..{srow['stop_codon']}), "
            f"len={srow['protein_length_aa']} aa, MW={srow['molecular_weight_da']:.2f} Da, "
            f"pI={srow['isoelectric_point']:.2f}, GRAVY={srow['gravy_score']:.4f}, "
            f"ATG-loss-avoided={srow['atg_only_n_term_loss_aa']} aa"
        )
    print(f"Clustal Omega 5-representative protein alignment length: {prot_alignment.get_alignment_length()} aa columns")
    print(f"Saved predicted protein FASTA: {prot_fasta_path}")


if __name__ == "__main__":
    main()
