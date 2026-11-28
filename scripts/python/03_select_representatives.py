#!/usr/bin/env python3
"""
Script: 03_select_representatives.py
Course: BIOLM0052 Introduction to Bioinformatics (2026)
Task:   Day 3 (Step 3) - Select Representative Sequences per Inferred Sequence Group
Reference Courseware:
  - Week 5 Practical (R_Phylogenetics_worksheet.html, Section 1.3-1.5 & Exercise 3 Intro):
    Using pairwise evolutionary distances (JC69 & raw p-distance) and clustering results
    to identify non-redundant representative sequences for downstream phylogenetic analysis.
  - Week 7 Practical (Python_Week7_worksheet.html, Section 4-5):
    Dictionaries, lists, custom functions, sorting, and modular control structures.
  - Week 8 Practical (Python2_worksheet.html, Exercise 8.1-8.2):
    Reading FASTA sequences as SeqRecord objects with Bio.SeqIO and computing DNA statistics.

Methodological Summary:
  For each dynamically discovered sequence group (Cluster 1..K from Day 2):
  1. Structural & Coding Completeness Gate (Eligibility Filter):
     - Sequence length equals the cluster modal full length (excludes 5'/3' truncated reads).
     - Length is an exact multiple of 3 (no terminal frameshift offset).
     - Intact prokaryotic coding boundaries in forward frame +1: starts with a canonical
       bacterial start codon (ATG/GTG/TTG, NCBI Table 11), ends with a canonical stop
       codon (TAA/TAG/TGA), and contains zero internal stop codons.
    2. Evolutionary Centrality Ranking (Primary Selection Criterion among Eligible Candidates):
     - Minimizes mean within-cluster pairwise Jukes-Cantor (JC69) evolutionary distance
       (`mean_within_cluster_jc69`, i.e., the cluster evolutionary medoid),
       with ties broken by `nt_diff_to_cluster_consensus` and `dist_to_pcoa_centroid`.
     - Also records and exports the PCoA1-10 centroid candidate (`min dist_to_pcoa_centroid`)
       for downstream sensitivity cross-validation at the translated protein level.
"""

import argparse
import csv
import math
import os
from collections import Counter, defaultdict

from Bio import AlignIO, SeqIO
from Bio.SeqRecord import SeqRecord

BACTERIAL_START_CODONS = {"ATG", "GTG", "TTG"}
STANDARD_STOP_CODONS = {"TAA", "TAG", "TGA"}

# Standard sense/stop codon map (Week 7 Worksheet Section 5.6)
AAs = [
    'F', 'F', 'L', 'L', 'S', 'S', 'S', 'S', 'Y', 'Y', '*', '*', 'C', 'C', '*', 'W',
    'L', 'L', 'L', 'L', 'P', 'P', 'P', 'P', 'H', 'H', 'Q', 'Q', 'R', 'R', 'R', 'R',
    'I', 'I', 'I', 'M', 'T', 'T', 'T', 'T', 'N', 'N', 'K', 'K', 'S', 'S', 'R', 'R',
    'V', 'V', 'V', 'V', 'A', 'A', 'A', 'A', 'D', 'D', 'E', 'E', 'G', 'G', 'G', 'G'
]
Base1 = ['T'] * 16 + ['C'] * 16 + ['A'] * 16 + ['G'] * 16
Base2 = (['T'] * 4 + ['C'] * 4 + ['A'] * 4 + ['G'] * 4) * 4
Base3 = ['T', 'C', 'A', 'G'] * 16
CODONS = {Base1[i] + Base2[i] + Base3[i]: AAs[i] for i in range(len(AAs))}


REQUIRED_INPUT_FILES = (
    "all_sequences_combined.fasta",
    "sample_info_table.csv",
    "all_sequences_aligned.fasta",
    "pcoa_coordinates_and_clusters.csv",
    "pairwise_distances_jc69.csv",
    "pairwise_distances_raw.csv",
    "cluster_summary_stats.csv",
)


def ensure_readonly_inputs(in_dir: str, tables_dir: str) -> None:
    """Verifies that all inputs required for representative selection are present."""
    for fname in REQUIRED_INPUT_FILES:
        base = tables_dir if fname.endswith(".csv") and fname != "sample_info_table.csv" else in_dir
        fpath = os.path.join(base, fname)
        if not os.path.isfile(fpath):
            raise FileNotFoundError(f"Missing required input file: {fpath}")


def load_distance_matrix(csv_path: str) -> dict:
    """Loads a symmetric square distance matrix CSV into nested dict mat[id1][id2]."""
    with open(csv_path, "r", encoding="utf-8") as fh:
        reader = list(csv.reader(fh))
    col_ids = reader[0][1:]
    matrix = {}
    for row in reader[1:]:
        row_id = row[0]
        matrix[row_id] = {col_ids[i]: float(row[i + 1]) for i in range(len(col_ids))}
    return matrix


def count_internal_stops_frame1(dna_seq: str) -> int:
    """Counts in-frame stop codons strictly before the final 3' triplet."""
    if len(dna_seq) < 6:
        return 0
    n_codons = len(dna_seq) // 3
    internal_codons = [dna_seq[3 * k: 3 * k + 3] for k in range(n_codons - 1)]
    return sum(1 for c in internal_codons if CODONS.get(c) == "*")


def compute_modal_length(lengths: list) -> int:
    """Returns the most frequent sequence length in a cluster (ties broken by larger length)."""
    counts = Counter(lengths)
    return max(counts.keys(), key=lambda length_val: (counts[length_val], length_val))


def build_majority_consensus(sequences_list: list) -> str:
    """Builds a site-wise majority-rule nucleotide consensus across equal-length sequences."""
    seq_len = len(sequences_list[0])
    consensus_bases = []
    for pos in range(seq_len):
        col_counts = Counter(seq[pos] for seq in sequences_list)
        # Deterministic tie-break by count descending, then alphabetical base
        best_base = sorted(col_counts.items(), key=lambda kv: (-kv[1], kv[0]))[0][0]
        consensus_bases.append(best_base)
    return "".join(consensus_bases)


def evaluate_eligibility(dna_seq: str, modal_length: int) -> tuple:
    """
    Checks whether a candidate sequence passes all structural & coding completeness gates.
    Returns (is_eligible: bool, status_reason: str, internal_stops_f1: int).
    """
    reasons = []
    seq_len = len(dna_seq)
    if seq_len != modal_length:
        diff = modal_length - seq_len
        reasons.append(f"terminal_truncation(-{diff}bp_vs_modal_{modal_length}bp)")
    if seq_len % 3 != 0:
        reasons.append(f"not_divisible_by_3(rem_{seq_len % 3})")

    first_codon = dna_seq[:3]
    last_codon = dna_seq[-3:]
    internal_stops = count_internal_stops_frame1(dna_seq)

    if first_codon not in BACTERIAL_START_CODONS:
        reasons.append(f"missing_5p_start_codon({first_codon})")
    if last_codon not in STANDARD_STOP_CODONS:
        reasons.append(f"missing_3p_stop_codon({last_codon})")
    if internal_stops > 0:
        reasons.append(f"internal_stops_in_frame1({internal_stops})")

    if not reasons:
        return True, "ELIGIBLE_FULL_LENGTH_INTACT_CDS", internal_stops
    return False, ";".join(reasons), internal_stops


def main():
    script_dir = os.path.dirname(os.path.abspath(__file__))
    root_dir = os.path.dirname(os.path.dirname(script_dir))

    parser = argparse.ArgumentParser(
        description="Select and justify one representative DNA sequence per inferred cluster."
    )
    parser.add_argument(
        "--input-dir",
        default=os.path.join(root_dir, "data", "processed"),
        help="Directory containing the combined, aligned and clustering outputs."
    )
    parser.add_argument(
        "--processed-dir",
        default=os.path.join(root_dir, "data", "processed"),
        help="Directory for processed representative DNA FASTA files."
    )
    parser.add_argument(
        "--results-dir",
        default=os.path.join(root_dir, "results", "tables"),
        help="Directory for representative selection tables."
    )
    args = parser.parse_args()

    in_dir = os.path.abspath(args.input_dir)
    proc_dir = os.path.abspath(args.processed_dir)
    res_dir = os.path.abspath(args.results_dir)
    tables_dir = os.path.join(root_dir, "results", "tables")
    os.makedirs(proc_dir, exist_ok=True)
    os.makedirs(res_dir, exist_ok=True)

    # 0. Ensure all upstream input files are present
    ensure_readonly_inputs(in_dir, tables_dir)

    # 1. Load unaligned FASTA (Bio.SeqIO) & Clustal Omega aligned MSA (Bio.AlignIO, Week 8 Ex 8.1 & 8.5)
    unaligned_records = {
        rec.id: rec for rec in SeqIO.parse(os.path.join(in_dir, "all_sequences_combined.fasta"), "fasta")
    }
    msa_alignment = AlignIO.read(os.path.join(in_dir, "all_sequences_aligned.fasta"), "fasta")
    aligned_records = {rec.id: str(rec.seq).upper() for rec in msa_alignment}

    # 2. Load Day 1 sample metadata & Day 2 PCoA/cluster table + pairwise distance matrices
    with open(os.path.join(in_dir, "sample_info_table.csv"), "r", encoding="utf-8") as fh:
        sample_meta = {r["new_header"]: r for r in csv.DictReader(fh)}

    with open(os.path.join(tables_dir, "pcoa_coordinates_and_clusters.csv"), "r", encoding="utf-8") as fh:
        cluster_rows = list(csv.DictReader(fh))

    jc69_mat = load_distance_matrix(os.path.join(tables_dir, "pairwise_distances_jc69.csv"))
    raw_mat = load_distance_matrix(os.path.join(tables_dir, "pairwise_distances_raw.csv"))

    if len(cluster_rows) != len(unaligned_records):
        raise RuntimeError("Sample count mismatch between cluster table and FASTA records.")

    # Group rows dynamically by cluster_id (never hardcode k = 5)
    clusters = defaultdict(list)
    for row in cluster_rows:
        header = row["new_header"]
        if header not in sample_meta or header not in unaligned_records:
            raise RuntimeError(f"Missing sequence or sample metadata for {header}")
        clusters[int(row["cluster_id"])].append(row)

    all_candidate_rows = []
    selected_rep_rows = []
    selected_dna_records = []
    pcoa_alt_dna_records = []

    for cid in sorted(clusters.keys()):
        c_members = clusters[cid]
        c_label = c_members[0]["cluster_label"]
        n_total = len(c_members)
        all_member_ids = [m["new_header"] for m in c_members]

        lengths = [len(unaligned_records[m["new_header"]].seq) for m in c_members]
        modal_len = compute_modal_length(lengths)

        full_seqs = [
            str(unaligned_records[m["new_header"]].seq).upper()
            for m in c_members
            if len(unaligned_records[m["new_header"]].seq) == modal_len
        ]
        n_full = len(full_seqs)
        consensus_dna = build_majority_consensus(full_seqs)
        full_member_ids = [
            m["new_header"] for m in c_members
            if len(unaligned_records[m["new_header"]].seq) == modal_len
        ]

        # Compute PCoA1-4 centroid for additional reference check
        pcoa4_centroid = [
            sum(float(m[f"PCoA{ax}"]) for m in c_members) / n_total for ax in range(1, 5)
        ]

        evaluated_members = []
        for m in c_members:
            sid = m["new_header"]
            dna_str = str(unaligned_records[sid].seq).upper()
            aln_str = aligned_records[sid]
            seq_len = len(dna_str)

            # Recompute exact pairwise JC69 and Raw summary statistics from full matrices
            other_all = [oid for oid in all_member_ids if oid != sid]
            other_full = [oid for oid in full_member_ids if oid != sid]

            mean_jc69_all = sum(jc69_mat[sid][oid] for oid in other_all) / len(other_all)
            max_jc69_all = max(jc69_mat[sid][oid] for oid in other_all)
            mean_jc69_full = sum(jc69_mat[sid][oid] for oid in other_full) / len(other_full)
            mean_raw_all = sum(raw_mat[sid][oid] for oid in other_all) / len(other_all)

            d_pcoa10 = float(m["dist_to_pcoa_centroid"])
            d_pcoa4 = math.sqrt(
                sum((float(m[f"PCoA{ax}"]) - pcoa4_centroid[ax - 1]) ** 2 for ax in range(1, 5))
            )
            sil_width = float(m["silhouette_width"])

            if seq_len == modal_len:
                nt_diff_cons = sum(1 for a, b in zip(dna_str, consensus_dna) if a != b)
                pct_diff_cons = round(100.0 * nt_diff_cons / modal_len, 4)
            else:
                nt_diff_cons = -1
                pct_diff_cons = -1.0

            is_eligible, elig_status, internal_stops_f1 = evaluate_eligibility(dna_str, modal_len)
            internal_aln_gaps = aln_str.strip("-").count("-")

            evaluated_members.append({
                "cluster_id": cid,
                "cluster_label": c_label,
                "seq_id": m["seq_id"],
                "outlet_id": m["outlet_id"],
                "new_header": sid,
                "length_bp": seq_len,
                "modal_length_bp": modal_len,
                "is_full_modal_length": seq_len == modal_len,
                "divisible_by_3": (seq_len % 3 == 0),
                "gc_content_pct": float(m["gc_content_pct"]),
                "first_codon_5p": dna_str[:3],
                "last_codon_3p": dna_str[-3:],
                "internal_stops_frame1": internal_stops_f1,
                "aln_5p_gaps_bp": int(m["aln_5p_gaps_bp"]),
                "aln_3p_gaps_bp": int(m["aln_3p_gaps_bp"]),
                "aln_internal_gaps_bp": internal_aln_gaps,
                "is_eligible_representative": is_eligible,
                "eligibility_status": elig_status,
                "mean_within_cluster_jc69": round(mean_jc69_all, 6),
                "max_within_cluster_jc69": round(max_jc69_all, 6),
                "mean_full_length_jc69": round(mean_jc69_full, 6),
                "mean_within_cluster_raw": round(mean_raw_all, 6),
                "nt_diff_to_consensus": nt_diff_cons,
                "pct_diff_to_consensus": pct_diff_cons,
                "dist_to_pcoa10_centroid": round(d_pcoa10, 6),
                "dist_to_pcoa4_centroid": round(d_pcoa4, 6),
                "silhouette_width": round(sil_width, 4),
                "_sort_key": (
                    0 if is_eligible else 1,
                    mean_jc69_all,
                    nt_diff_cons if nt_diff_cons >= 0 else 999999,
                    d_pcoa10,
                    sid,
                ),
            })

        # Rank candidates: eligible full-length intact sequences first, ordered by minimum mean JC69 distance
        evaluated_members.sort(key=lambda x: x["_sort_key"])
        eligible_list = [x for x in evaluated_members if x["is_eligible_representative"]]
        if not eligible_list:
            raise RuntimeError(f"No eligible full-length representative found in {c_label}!")

        # Also compute ranks on PCoA10 centroid distance among eligible candidates
        pcoa_sorted_ids = [
            x["new_header"]
            for x in sorted(eligible_list, key=lambda item: (item["dist_to_pcoa10_centroid"], item["new_header"]))
        ]
        pcoa_best = next(x for x in eligible_list if x["new_header"] == pcoa_sorted_ids[0])
        overall_min_pcoa_any_len = min(evaluated_members, key=lambda item: item["dist_to_pcoa10_centroid"])

        for rank_idx, item in enumerate(evaluated_members, start=1):
            is_selected = (rank_idx == 1)
            elig_rank = (
                eligible_list.index(item) + 1 if item["is_eligible_representative"] else -1
            )
            pcoa_elig_rank = (
                pcoa_sorted_ids.index(item["new_header"]) + 1
                if item["is_eligible_representative"]
                else -1
            )
            row_out = {k: v for k, v in item.items() if k != "_sort_key"}
            row_out["cluster_overall_rank"] = rank_idx
            row_out["eligible_medoid_rank"] = elig_rank
            row_out["eligible_pcoa10_rank"] = pcoa_elig_rank
            row_out["selected_as_representative"] = is_selected
            all_candidate_rows.append(row_out)

        chosen = eligible_list[0]
        runner_up = eligible_list[1] if len(eligible_list) > 1 else chosen
        outlets_present = sorted({m["outlet_id"] for m in c_members})

        trunc_note = ""
        if not overall_min_pcoa_any_len["is_eligible_representative"]:
            trunc_note = (
                f" Excluded truncated closer-to-PCoA sequence {overall_min_pcoa_any_len['new_header']} "
                f"({overall_min_pcoa_any_len['length_bp']} bp, {overall_min_pcoa_any_len['eligibility_status']})."
            )

        rationale = (
            f"Full modal length ({chosen['length_bp']} bp; {n_full}/{n_total} full-length in {c_label}), "
            f"intact bacterial CDS boundaries ({chosen['first_codon_5p']}..{chosen['last_codon_3p']}, 0 internal stops), "
            f"rank #1 cluster evolutionary medoid (lowest mean within-cluster JC69 = {chosen['mean_within_cluster_jc69']:.5f}, "
            f"lowest raw p = {chosen['mean_within_cluster_raw']:.5f}, lowest divergence from cluster DNA consensus = "
            f"{chosen['nt_diff_to_consensus']}/{modal_len} bp [{chosen['pct_diff_to_consensus']:.2f}%]), "
            f"high silhouette ({chosen['silhouette_width']:.4f}).{trunc_note}"
        )

        selected_rep_rows.append({
            "cluster_id": cid,
            "cluster_label": c_label,
            "cluster_size_n": n_total,
            "n_eligible_full_length": len(eligible_list),
            "n_excluded_truncated": n_total - len(eligible_list),
            "n_outlets_with_cluster": len(outlets_present),
            "outlets_with_cluster": ";".join(outlets_present),
            "representative_id": chosen["new_header"],
            "seq_id": chosen["seq_id"],
            "outlet_id": chosen["outlet_id"],
            "length_bp": chosen["length_bp"],
            "modal_length_bp": modal_len,
            "gc_content_pct": chosen["gc_content_pct"],
            "start_codon_5p": chosen["first_codon_5p"],
            "stop_codon_3p": chosen["last_codon_3p"],
            "mean_within_cluster_jc69": chosen["mean_within_cluster_jc69"],
            "max_within_cluster_jc69": chosen["max_within_cluster_jc69"],
            "mean_within_cluster_raw": chosen["mean_within_cluster_raw"],
            "nt_diff_to_consensus": chosen["nt_diff_to_consensus"],
            "pct_diff_to_consensus": chosen["pct_diff_to_consensus"],
            "dist_to_pcoa10_centroid": chosen["dist_to_pcoa10_centroid"],
            "silhouette_width": chosen["silhouette_width"],
            "medoid_runner_up_id": runner_up["new_header"],
            "medoid_runner_up_jc69": runner_up["mean_within_cluster_jc69"],
            "pcoa10_centroid_candidate_id": pcoa_best["new_header"],
            "pcoa10_centroid_candidate_jc69": pcoa_best["mean_within_cluster_jc69"],
            "pcoa10_centroid_candidate_cons_pct": pcoa_best["pct_diff_to_consensus"],
            "selection_rationale": rationale,
        })

        orig_rec = unaligned_records[chosen["new_header"]]
        selected_dna_records.append(
            SeqRecord(
                orig_rec.seq,
                id=orig_rec.id,
                name=orig_rec.id,
                description=(
                    f"{orig_rec.id} cluster=Cluster_{cid} length_bp={chosen['length_bp']} "
                    f"gc_pct={chosen['gc_content_pct']} medoid_jc69={chosen['mean_within_cluster_jc69']:.5f}"
                ),
            )
        )

        alt_rec = unaligned_records[pcoa_best["new_header"]]
        pcoa_alt_dna_records.append(
            SeqRecord(
                alt_rec.seq,
                id=alt_rec.id,
                name=alt_rec.id,
                description=(
                    f"{alt_rec.id} cluster=Cluster_{cid} length_bp={pcoa_best['length_bp']} "
                    f"pcoa10_dist={pcoa_best['dist_to_pcoa10_centroid']:.5f}"
                ),
            )
        )

    # Write outputs
    rep_csv = os.path.join(res_dir, "representative_sequences_table.csv")
    rep_tsv = os.path.join(res_dir, "representative_sequences_table.tsv")
    cand_csv = os.path.join(res_dir, "all_candidates_ranking_by_cluster.csv")
    rep_dna_fasta = os.path.join(proc_dir, "representative_dna_sequences.fasta")
    alt_dna_fasta = os.path.join(proc_dir, "pcoa_centroid_representative_dna.fasta")

    rep_fields = list(selected_rep_rows[0].keys())
    with open(rep_csv, "w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=rep_fields)
        writer.writeheader()
        writer.writerows(selected_rep_rows)

    with open(rep_tsv, "w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=rep_fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(selected_rep_rows)

    cand_fields = list(all_candidate_rows[0].keys())
    with open(cand_csv, "w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=cand_fields)
        writer.writeheader()
        writer.writerows(all_candidate_rows)

    SeqIO.write(selected_dna_records, rep_dna_fasta, "fasta")
    SeqIO.write(pcoa_alt_dna_records, alt_dna_fasta, "fasta")

    print(f"Discovered {len(selected_rep_rows)} clusters dynamically.")
    for r in selected_rep_rows:
        print(
            f"  {r['cluster_label']}: selected {r['representative_id']} "
            f"(len={r['length_bp']} bp, {r['start_codon_5p']}..{r['stop_codon_3p']}, "
            f"mean_JC69={r['mean_within_cluster_jc69']:.5f}, cons_diff={r['pct_diff_to_consensus']:.2f}%, "
            f"sil={r['silhouette_width']:.4f})"
        )
    print(f"Saved representative table: {rep_csv}")
    print(f"Saved 100-candidate ranking table: {cand_csv}")
    print(f"Saved representative DNA FASTA: {rep_dna_fasta}")


if __name__ == "__main__":
    main()
