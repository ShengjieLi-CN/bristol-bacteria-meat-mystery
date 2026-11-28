#!/usr/bin/env python3
"""
Script: 05_pandas_summaries.py
Course: BIOLM0052 Introduction to Bioinformatics (2026)
Task:   Day 3 - Tabular Data Integration with Pandas
Reference Courseware:
  - Week 8 Practical (Python2_worksheet.html):
    * Exercise 6 (6.1-6.7): Loading CSVs into `pandas.DataFrame` (`pd.read_csv`), checking
      missing values (`isna`) and duplicates (`duplicated`), filtering/sorting, computing
      grouped descriptive statistics (`groupby`, `describe`), and correlation matrices (`corr`).
    * Exercise 8.2: Constructing a 100-sequence DNA DataFrame (`seq_name`, `GC_content`,
      `n_motif` [`ATG`], `n_ambiguous`).
    * Exercise 8.4: Summarising protein sequence length (aa) and molecular weight (Da).
    * Exercise 8.6 (Putting it all together): Merging DNA and Protein DataFrames into a
      combined summary table (`representative_dna_protein_summary.csv`) and exploring
      descriptive correlations between segment DNA GC content and amino acid composition
      (`GARP` vs `FYMINK`) and protein properties.
"""

import argparse
import os
import platform
import shutil
import subprocess
import sys

import Bio
import numpy as np
import pandas as pd

# Colorblind-safe Okabe-Ito 5-cluster palette (consistent with Day 2 cluster figures)
CLUSTER_PALETTE = {
    "Cluster 1": "#0072B2",
    "Cluster 2": "#56B4E9",
    "Cluster 3": "#009E73",
    "Cluster 4": "#E69F00",
    "Cluster 5": "#D55E00",
}


def save_python_session_info(out_path: str, day3_dir: str) -> None:
    """Logs exact Python interpreter, Clustal Omega, and scientific library versions."""
    clustalo_bin = os.environ.get("CLUSTALO_BIN") or os.path.join(day3_dir, "bin", "clustalo")
    if not (os.path.isfile(clustalo_bin) and os.access(clustalo_bin, os.X_OK)):
        clustalo_bin = shutil.which("clustalo") or "unavailable"
    clustalo_ver = "unavailable"
    if clustalo_bin != "unavailable":
        res = subprocess.run([clustalo_bin, "--version"], capture_output=True, text=True, check=False)
        if res.returncode == 0:
            clustalo_ver = res.stdout.strip()

    lines = [
        "======================================================================",
        "  BIOLM0052 Day 3 Python Scientific Computing Session Info",
        "======================================================================",
        f"Python Executable : {sys.executable}",
        f"Python Version    : {sys.version.splitlines()[0]}",
        f"Platform          : {platform.platform()}",
        f"Clustal Omega     : {clustalo_ver}",
        f"biopython         : {Bio.__version__}",
        f"pandas            : {pd.__version__}",
        f"numpy             : {np.__version__}",
        "======================================================================",
    ]
    with open(out_path, "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")


def main():
    script_dir = os.path.dirname(os.path.abspath(__file__))
    root_dir = os.path.dirname(os.path.dirname(script_dir))

    parser = argparse.ArgumentParser(
        description="Run Week 8 Pandas DataFrame analyses and generate Matplotlib diagnostic figures."
    )
    parser.add_argument(
        "--input-dir",
        default=os.path.join(root_dir, "data", "processed"),
        help="Directory containing the sample information table."
    )
    parser.add_argument(
        "--results-dir",
        default=os.path.join(root_dir, "results", "tables"),
        help="Results output directory for tables."
    )
    args = parser.parse_args()

    in_dir = os.path.abspath(args.input_dir)
    res_dir = os.path.abspath(args.results_dir)
    fig_dir = os.path.join(root_dir, "results", "figures")
    os.makedirs(fig_dir, exist_ok=True)

    save_python_session_info(os.path.join(res_dir, "python_session_info.txt"), root_dir)

    # ==========================================================================
    # 1. Load Datasets into Pandas DataFrames & Cleanliness Checks (Week 8 Ex 6.7)
    # ==========================================================================
    sample_df = pd.read_csv(os.path.join(in_dir, "sample_info_table.csv"))
    cand_df = pd.read_csv(os.path.join(res_dir, "all_candidates_ranking_by_cluster.csv"))
    rep_df = pd.read_csv(os.path.join(res_dir, "representative_sequences_table.csv"))
    orf_sum_df = pd.read_csv(
        os.path.join(res_dir, "orf_selection_summary.csv"),
        dtype={"selected_frame": str, "runner_up_frame": str},
    )
    orf_6f_df = pd.read_csv(
        os.path.join(res_dir, "orf_6frame_candidates_all_reps.csv"),
        dtype={"reading_frame": str},
    )
    prot_df = pd.read_csv(os.path.join(res_dir, "protein_physicochemical_stats.csv"))
    pw_id_df = pd.read_csv(os.path.join(res_dir, "representative_protein_pairwise_identity.csv"))

    for name, df_obj in [
        ("sample_info_table", sample_df),
        ("all_candidates_ranking", cand_df),
        ("representative_sequences", rep_df),
        ("orf_selection_summary", orf_sum_df),
        ("orf_6frame_candidates", orf_6f_df),
        ("protein_physicochemical_stats", prot_df),
        ("representative_protein_pairwise_identity", pw_id_df),
    ]:
        if int(df_obj.isna().sum().sum()) != 0:
            raise ValueError(f"Unexpected NaN missing values detected in {name}")
        if int(df_obj.duplicated().sum()) != 0:
            raise ValueError(f"Unexpected duplicate rows detected in {name}")

    # Week 8 Exercise 8.2: 100-sequence DNA statistics DataFrame
    dna_100_df = pd.merge(
        cand_df[
            [
                "new_header", "seq_id", "outlet_id", "cluster_id", "cluster_label",
                "length_bp", "modal_length_bp", "is_eligible_representative",
                "selected_as_representative", "mean_within_cluster_jc69", "silhouette_width",
            ]
        ],
        sample_df[["new_header", "gc_content_pct", "atg_motif_count", "ambiguous_bases_count"]],
        on="new_header",
        how="inner",
        validate="one_to_one",
    ).rename(
        columns={
            "new_header": "seq_name",
            "gc_content_pct": "GC_content",
            "atg_motif_count": "n_motif_ATG",
            "ambiguous_bases_count": "n_ambiguous",
        }
    )

    # ==========================================================================
    # 2. Grouped Candidate Summary Statistics via Pandas (Week 8 Ex 6.2-6.5)
    # ==========================================================================
    grp_summary = (
        cand_df.groupby(["cluster_id", "cluster_label", "is_eligible_representative"], as_index=False)
        .agg(
            n_sequences=("new_header", "count"),
            min_length_bp=("length_bp", "min"),
            max_length_bp=("length_bp", "max"),
            mean_length_bp=("length_bp", "mean"),
            mean_gc_pct=("gc_content_pct", "mean"),
            sd_gc_pct=("gc_content_pct", "std"),
            min_mean_jc69=("mean_within_cluster_jc69", "min"),
            mean_jc69=("mean_within_cluster_jc69", "mean"),
            max_mean_jc69=("mean_within_cluster_jc69", "max"),
            mean_silhouette=("silhouette_width", "mean"),
        )
        .sort_values(["cluster_id", "is_eligible_representative"], ascending=[True, False])
    )
    grp_summary["sd_gc_pct"] = grp_summary["sd_gc_pct"].fillna(0.0).round(4)
    for col in ["mean_length_bp", "mean_gc_pct", "min_mean_jc69", "mean_jc69", "max_mean_jc69", "mean_silhouette"]:
        grp_summary[col] = grp_summary[col].round(5)
    grp_summary.to_csv(os.path.join(res_dir, "cluster_candidates_pandas_summary.csv"), index=False)

    # ==========================================================================
    # 3. Merge DNA, ORF & Protein DataFrames + GC Correlation (Week 8 Ex 8.6)
    # ==========================================================================
    dna_rep_cols = rep_df[
        [
            "cluster_id", "cluster_label", "representative_id", "outlet_id",
            "cluster_size_n", "n_eligible_full_length", "length_bp", "gc_content_pct",
            "mean_within_cluster_jc69", "pct_diff_to_consensus", "silhouette_width",
        ]
    ]
    orf_rep_cols = orf_sum_df[
        [
            "cluster_id", "representative_id", "selected_frame", "start_codon", "stop_codon",
            "cds_coverage_pct", "atg_only_n_term_loss_aa", "cds_gc1_pct", "cds_gc2_pct", "cds_gc3_pct",
        ]
    ]
    merged_df = pd.merge(
        dna_rep_cols, orf_rep_cols, on=["cluster_id", "representative_id"], validate="one_to_one"
    )
    merged_df = pd.merge(
        merged_df,
        prot_df.drop(columns=["cluster_label"]),
        on=["cluster_id", "representative_id"],
        validate="one_to_one",
    )

    # Aggregate amino-acid classes sensitive to nucleotide GC vs AT composition:
    # GARP: Gly (GGN), Ala (GCN), Arg (CGN/AGR), Pro (CCN) -> GC-rich codons
    # FYMINK: Phe (TTY), Tyr (TAY), Met (ATG), Ile (ATH), Asn (AAY), Lys (AAR) -> AT-rich codons
    merged_df["gc_rich_GARP_pct"] = (
        merged_df["pct_G"] + merged_df["pct_A"] + merged_df["pct_R"] + merged_df["pct_P"]
    ).round(2)
    merged_df["at_rich_FYMINK_pct"] = (
        merged_df["pct_F"] + merged_df["pct_Y"] + merged_df["pct_M"]
        + merged_df["pct_I"] + merged_df["pct_N"] + merged_df["pct_K"]
    ).round(2)
    merged_df["acidic_DE_pct"] = (merged_df["pct_D"] + merged_df["pct_E"]).round(2)

    merged_df.to_csv(os.path.join(res_dir, "representative_dna_protein_summary.csv"), index=False)

    # Exploratory correlation analysis across the 5 representative sequences (n = 5)
    target_metrics = [
        ("cds_gc1_pct", "First codon position GC1 (%)"),
        ("cds_gc2_pct", "Second codon position GC2 (%)"),
        ("cds_gc3_pct", "Third wobble position GC3 (%)"),
        ("gc_rich_GARP_pct", "GC-codon amino acids G+A+R+P (%)"),
        ("at_rich_FYMINK_pct", "AT-codon amino acids F+Y+M+I+N+K (%)"),
        ("protein_length_aa", "Predicted protein length (aa)"),
        ("molecular_weight_da", "Predicted molecular weight (Da)"),
        ("isoelectric_point", "Theoretical isoelectric point (pI)"),
        ("gravy_score", "Hydropathy GRAVY score"),
    ]
    corr_cols = list(dict.fromkeys(["gc_content_pct", "cds_gc3_pct"] + [m[0] for m in target_metrics]))
    pearson_mat = merged_df[corr_cols].corr(method="pearson")
    spearman_mat = merged_df[corr_cols].corr(method="spearman")

    corr_rows = []
    for col_key, desc_label in target_metrics:
        corr_rows.append({
            "metric_column": col_key,
            "metric_description": desc_label,
            "n_representatives": len(merged_df),
            "min_value": round(float(merged_df[col_key].min()), 4),
            "max_value": round(float(merged_df[col_key].max()), 4),
            "pearson_r_vs_dna_gc": round(float(pearson_mat.loc["gc_content_pct", col_key]), 4),
            "spearman_rho_vs_dna_gc": round(float(spearman_mat.loc["gc_content_pct", col_key]), 4),
            "pearson_r_vs_gc3": round(float(pearson_mat.loc["cds_gc3_pct", col_key]), 4),
            "spearman_rho_vs_gc3": round(float(spearman_mat.loc["cds_gc3_pct", col_key]), 4),
        })
    corr_out_df = pd.DataFrame(corr_rows)
    corr_out_df.to_csv(os.path.join(res_dir, "gc_vs_protein_correlations.csv"), index=False)


    print("Completed Pandas tabular integration:")
    print("  Saved: results/representative_dna_protein_summary.csv")
    print("  Saved: results/cluster_candidates_pandas_summary.csv")
    print("  Saved: results/gc_vs_protein_correlations.csv")
    print("  Saved: results/python_session_info.txt")


if __name__ == "__main__":
    main()