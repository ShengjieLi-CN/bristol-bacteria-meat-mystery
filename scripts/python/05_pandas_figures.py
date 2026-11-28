#!/usr/bin/env python3
"""
Script: 03_pandas_matplotlib_analysis.py
Course: BIOLM0052 Introduction to Bioinformatics (2026)
Task:   Day 3 - Tabular Data Integration with Pandas & Scientific Visualization with Matplotlib
Reference Courseware:
  - Week 8 Practical (Python2_worksheet.html):
    * Exercise 6 (6.1-6.7): Loading CSVs into `pandas.DataFrame` (`pd.read_csv`), checking
      missing values (`isna`) and duplicates (`duplicated`), filtering/sorting, computing
      grouped descriptive statistics (`groupby`, `describe`), and correlation matrices (`corr`).
    * Exercise 8.2: Constructing a 100-sequence DNA DataFrame (`seq_name`, `GC_content`,
      `n_motif` [`ATG`], `n_ambiguous`) and plotting a GC content histogram.
    * Exercise 8.4: Plotting Protein Sequence Length (aa) vs Molecular Weight (Da) with
      `matplotlib.pyplot`.
    * Exercise 8.6 (Putting it all together): Merging DNA and Protein DataFrames into a
      combined summary table (`representative_dna_protein_summary.csv`), visualizing
      pairwise protein similarity, and exploring descriptive correlations between segment
      DNA GC content and amino acid composition (`GARP` vs `FYMINK`) and protein properties.
"""

import argparse
import os
import platform
import shutil
import subprocess
import sys

import Bio
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

# Determinism in SVG element IDs across runs
plt.rcParams["svg.hashsalt"] = "BIOLM0052_DAY3_2026"
plt.rcParams["font.sans-serif"] = ["DejaVu Sans", "Arial", "Liberation Sans"]
plt.rcParams["axes.unicode_minus"] = False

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
        f"matplotlib        : {matplotlib.__version__}",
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

    # ==========================================================================
    # 4. Figure 1: Candidate Eligibility/Medoid Selection & 100-Isolate GC Histogram
    # ==========================================================================
    fig1, (ax1a, ax1b) = plt.subplots(1, 2, figsize=(13.0, 5.2), dpi=300)

    for clabel, grp in cand_df.groupby("cluster_label"):
        color = CLUSTER_PALETTE[clabel]
        elig = grp[grp["is_eligible_representative"] & (~grp["selected_as_representative"])]
        trunc = grp[~grp["is_eligible_representative"]]
        sel = grp[grp["selected_as_representative"]]

        ax1a.scatter(
            elig["length_bp"], elig["mean_within_cluster_jc69"],
            c=color, marker="o", s=42, alpha=0.75, edgecolors="none",
            label=f"{clabel} eligible full-length",
        )
        ax1a.scatter(
            trunc["length_bp"], trunc["mean_within_cluster_jc69"],
            c=color, marker="x", s=46, linewidths=1.3, alpha=0.85,
        )
        ax1a.scatter(
            sel["length_bp"], sel["mean_within_cluster_jc69"],
            c=color, marker="*", s=210, edgecolors="black", linewidths=0.9, zorder=5,
        )

    # Annotate key truncated examples (seq003_outlet_08 and seq024_outlet_05)
    for target_id, label_txt, offset_xy in [
        ("seq003_outlet_08", "seq003 (3450 bp,\nno 3' stop)", (-135, -0.0048)),
        ("seq024_outlet_05", "seq024 (3439 bp,\nframe +2)", (-210, -0.0008)),
    ]:
        trow = cand_df[cand_df["new_header"] == target_id].iloc[0]
        ax1a.annotate(
            label_txt,
            xy=(trow["length_bp"], trow["mean_within_cluster_jc69"]),
            xytext=(trow["length_bp"] + offset_xy[0], trow["mean_within_cluster_jc69"] + offset_xy[1]),
            fontsize=7.5,
            arrowprops={"arrowstyle": "->", "lw": 0.7, "color": "#444444"},
        )

    ax1a.set_xlabel("Unaligned DNA Sequence Length (bp)", fontsize=10)
    ax1a.set_ylabel("Mean Within-Cluster JC69 Distance", fontsize=10)
    ax1a.set_title("A. Candidate Length vs. Within-Cluster JC69 Distance\n(Stars = Selected Medoids; Crosses = Excluded Truncated)", fontsize=10.5)
    ax1a.grid(True, linestyle="--", alpha=0.3)
    ax1a.legend(fontsize=7.8, loc="upper left", frameon=True)

    # Panel B: Week 8 Exercise 8.2 GC_content histogram across all 100 sequences
    bins = np.linspace(38.0, 68.0, 31)
    gc_by_cluster = [
        dna_100_df[dna_100_df["cluster_label"] == f"Cluster {c}"]["GC_content"].values
        for c in range(1, 6)
    ]
    colors_list = [CLUSTER_PALETTE[f"Cluster {c}"] for c in range(1, 6)]
    labels_list = [f"Cluster {c} (n={len(gc_by_cluster[c-1])})" for c in range(1, 6)]
    ax1b.hist(
        gc_by_cluster, bins=bins, stacked=True, color=colors_list,
        edgecolor="white", linewidth=0.5, label=labels_list, alpha=0.9,
    )
    for _, r in merged_df.iterrows():
        ax1b.axvline(
            r["gc_content_pct"], color=CLUSTER_PALETTE[r["cluster_label"]],
            linestyle="--", linewidth=1.2, alpha=0.9,
        )
    ax1b.set_xlabel("DNA GC Content (%)", fontsize=10)
    ax1b.set_ylabel("Number of Bacterial Isolates", fontsize=10)
    ax1b.set_title("B. DNA GC Content Distribution Across 100 Isolates\n(Dashed Lines = Selected Cluster Representatives)", fontsize=10.5)
    ax1b.grid(True, axis="y", linestyle="--", alpha=0.3)
    ax1b.legend(fontsize=8.0, loc="upper left", frameon=True)

    fig1.tight_layout()
    fig1.savefig(os.path.join(fig_dir, "fig1_candidates_and_gc_distribution.png"), dpi=300)
    fig1.savefig(os.path.join(fig_dir, "fig1_candidates_and_gc_distribution.svg"), metadata={"Date": None})
    plt.close(fig1)

    # ==========================================================================
    # 5. Figure 2: Six-Frame ORF Comparison & Frame +1 Codon-Position GC Profile
    # ==========================================================================
    fig2, (ax2a, ax2b) = plt.subplots(1, 2, figsize=(13.2, 5.2), dpi=300)

    frames_order = ["+1", "+2", "+3", "-1", "-2", "-3"]
    frame_colors = ["#0072B2", "#999999", "#BBBBBB", "#D55E00", "#E69F00", "#CC79A7"]
    x_clusters = np.arange(len(merged_df))
    bar_w = 0.13

    for f_idx, fr_label in enumerate(frames_order):
        sub_f = (
            orf_6f_df[orf_6f_df["reading_frame"] == fr_label]
            .sort_values("cluster_id")
        )
        offsets = x_clusters + (f_idx - 2.5) * bar_w
        bars = ax2a.bar(
            offsets, sub_f["longest_bact_orf_aa"].values, width=bar_w,
            color=frame_colors[f_idx], edgecolor="black", linewidth=0.4,
            label=f"Frame {fr_label}",
        )
        if fr_label == "+1":
            # Mark ATG-only ORF lengths on the +1 bars
            atg_vals = sub_f["longest_atg_orf_aa"].values
            ax2a.scatter(
                offsets, atg_vals, marker="_", color="yellow", s=90, linewidths=2.0,
                zorder=6, label="Frame +1 (internal ATG-only)",
            )

    ax2a.set_xticks(x_clusters)
    ax2a.set_xticklabels([f"C{r.cluster_id}\n({r.representative_id.split('_')[0]})" for _, r in merged_df.iterrows()], fontsize=8.5)
    ax2a.set_ylim(0, 1440)
    ax2a.set_ylabel("Longest ATG/GTG/TTG ORF Length (aa)", fontsize=10)
    ax2a.set_title("A. Six-Frame Candidate ORF Lengths per Representative\n(Yellow Tick on +1 = Internal ATG-Only Length)", fontsize=10.5)
    ax2a.grid(True, axis="y", linestyle="--", alpha=0.3)
    ax2a.legend(fontsize=7.6, ncol=2, loc="upper right", frameon=True)

    # Panel B: GC1, GC2, GC3 across Clusters 1..5 in selected Frame +1
    ax2b.plot(x_clusters, merged_df["cds_gc1_pct"], marker="o", linewidth=1.8, color="#0072B2", label="GC1 (1st codon pos)")
    ax2b.plot(x_clusters, merged_df["cds_gc2_pct"], marker="s", linewidth=1.8, color="#009E73", label="GC2 (2nd codon pos)")
    ax2b.plot(x_clusters, merged_df["cds_gc3_pct"], marker="^", linewidth=2.0, color="#D55E00", label="GC3 (3rd wobble pos)")
    ax2b.plot(x_clusters, merged_df["gc_content_pct"], marker="d", linestyle="--", linewidth=1.3, color="#444444", label="Overall DNA GC%")

    # Annotate -1 stop counts (= +1 TTA/CTA/TCA counts) along GC3 points
    minus1_stops = (
        orf_6f_df[orf_6f_df["reading_frame"] == "-1"]
        .sort_values("cluster_id")["total_stop_codons_in_frame"]
        .values
    )
    gc3_offsets = [(-0.18, -6.2), (-0.22, -6.2), (-0.25, -6.5), (0.08, -5.8), (-0.32, 4.5)]
    for idx_c, n_st in enumerate(minus1_stops):
        gc3_y = merged_df["cds_gc3_pct"].iloc[idx_c]
        dx, dy = gc3_offsets[idx_c]
        ax2b.annotate(
            f"-1 stops={n_st}",
            xy=(idx_c, gc3_y),
            xytext=(idx_c + dx, gc3_y + dy),
            fontsize=7.5,
            color="#8B2500",
        )

    ax2b.set_xticks(x_clusters)
    ax2b.set_xticklabels([f"Cluster {r.cluster_id}" for _, r in merged_df.iterrows()], fontsize=9)
    ax2b.set_ylim(18, 100)
    ax2b.set_ylabel("GC Percentage (%)", fontsize=10)
    ax2b.set_title("B. Frame +1 Codon-Position GC Bias (GC1, GC2, GC3)\n& Antisense -1 Stop Codon Counts", fontsize=10.5)
    ax2b.grid(True, linestyle="--", alpha=0.3)
    ax2b.legend(fontsize=8.0, loc="lower left", frameon=True)

    fig2.tight_layout()
    fig2.savefig(os.path.join(fig_dir, "fig2_six_frame_orf_and_codon_gc.png"), dpi=300)
    fig2.savefig(os.path.join(fig_dir, "fig2_six_frame_orf_and_codon_gc.svg"), metadata={"Date": None})
    plt.close(fig2)

    # ==========================================================================
    # 6. Figure 3: Week 8 Ex 8.4 & 8.6 Protein Properties, Identity & GC vs AA
    # ==========================================================================
    fig3, (ax3a, ax3b, ax3c) = plt.subplots(1, 3, figsize=(15.6, 4.9), dpi=300)

    # Panel A: Week 8 Ex 8.4 Sequence Length (aa) vs Molecular Weight (kDa)
    mw_kda = merged_df["molecular_weight_da"] / 1000.0
    label_offsets_3a = {
        1: (1.2, -0.58),
        2: (1.4, -0.35),
        3: (1.4, -0.38),
        4: (-13.5, -0.65),
        5: (1.4, -0.35),
    }
    for _, r in merged_df.iterrows():
        cid = int(r["cluster_id"])
        c_col = CLUSTER_PALETTE[r["cluster_label"]]
        ax3a.scatter(
            r["protein_length_aa"], r["molecular_weight_da"] / 1000.0,
            color=c_col, s=95, edgecolors="black", linewidths=0.8, zorder=4,
        )
        dx, dy = label_offsets_3a[cid]
        ax3a.annotate(
            f"C{cid} ({r['representative_id'].split('_')[0]})\npI={r['isoelectric_point']:.2f}",
            xy=(r["protein_length_aa"], r["molecular_weight_da"] / 1000.0),
            xytext=(r["protein_length_aa"] + dx, r["molecular_weight_da"] / 1000.0 + dy),
            fontsize=7.5,
        )
    slope, intercept = np.polyfit(merged_df["protein_length_aa"], mw_kda, 1)
    x_line = np.linspace(merged_df["protein_length_aa"].min() - 4, merged_df["protein_length_aa"].max() + 6, 50)
    r_len_mw = merged_df["protein_length_aa"].corr(merged_df["molecular_weight_da"])
    ax3a.plot(x_line, slope * x_line + intercept, linestyle="--", color="#555555", linewidth=1.2, label=f"Linear fit (r = {r_len_mw:.3f})")
    ax3a.set_xlim(merged_df["protein_length_aa"].min() - 5, merged_df["protein_length_aa"].max() + 10)
    ax3a.set_ylim(127.0, 136.8)
    ax3a.set_xlabel("Predicted Protein Length (aa)", fontsize=9.5)
    ax3a.set_ylabel("Predicted Molecular Weight (kDa)", fontsize=9.5)
    ax3a.set_title("A. Protein Length vs. Molecular Weight\n(Week 8 Ex 8.4 ProtParam)", fontsize=10)
    ax3a.grid(True, linestyle="--", alpha=0.3)
    ax3a.legend(fontsize=8.0, loc="upper left")

    # Panel B: 5x5 Pairwise Full-Length Protein Identity Heatmap
    k_n = len(merged_df)
    id_mat = np.zeros((k_n, k_n), dtype=float)
    for _, prow in pw_id_df.iterrows():
        i = int(prow["cluster_a"].split()[1]) - 1
        j = int(prow["cluster_b"].split()[1]) - 1
        id_mat[i, j] = prow["full_protein_identity_pct"]
        id_mat[j, i] = prow["full_protein_identity_pct"]

    im = ax3b.imshow(id_mat, cmap="YlGnBu", vmin=45.0, vmax=100.0)
    for i in range(k_n):
        for j in range(k_n):
            txt_col = "white" if id_mat[i, j] > 78.0 else "black"
            ax3b.text(j, i, f"{id_mat[i, j]:.1f}%", ha="center", va="center", fontsize=8.0, color=txt_col)
    ax3b.set_xticks(range(k_n))
    ax3b.set_yticks(range(k_n))
    ax3b.set_xticklabels([f"C{i+1}" for i in range(k_n)], fontsize=9)
    ax3b.set_yticklabels([f"C{i+1}" for i in range(k_n)], fontsize=9)
    ax3b.set_title("B. Pairwise Full-Length Protein\nIdentity (%) Across Clusters", fontsize=10)
    fig3.colorbar(im, ax=ax3b, fraction=0.046, pad=0.04, label="Identity (%)")

    # Panel C: Week 8 Ex 8.6 Step 9 - DNA GC% vs Amino Acid Composition (GARP vs FYMINK)
    df_gc_sorted = merged_df.sort_values("gc_content_pct")
    r_garp = merged_df["gc_content_pct"].corr(merged_df["gc_rich_GARP_pct"])
    r_fymink = merged_df["gc_content_pct"].corr(merged_df["at_rich_FYMINK_pct"])
    ax3c.plot(
        df_gc_sorted["gc_content_pct"], df_gc_sorted["gc_rich_GARP_pct"],
        marker="o", linewidth=1.8, color="#0072B2",
        label=f"GC-rich codons: G+A+R+P (r = {r_garp:+.2f})",
    )
    ax3c.plot(
        df_gc_sorted["gc_content_pct"], df_gc_sorted["at_rich_FYMINK_pct"],
        marker="s", linewidth=1.8, color="#D55E00",
        label=f"AT-rich codons: F+Y+M+I+N+K (r = {r_fymink:+.2f})",
    )
    ax3c.plot(
        df_gc_sorted["gc_content_pct"], df_gc_sorted["acidic_DE_pct"],
        marker="^", linestyle="--", linewidth=1.4, color="#009E73",
        label="Acidic residues: D+E (%)",
    )
    for _, r in df_gc_sorted.iterrows():
        cid = int(r["cluster_id"])
        dy_c = -1.25 if cid in (4, 5) else 0.65
        ax3c.annotate(
            f"C{cid}",
            xy=(r["gc_content_pct"], r["gc_rich_GARP_pct"]),
            xytext=(r["gc_content_pct"] - 0.8, r["gc_rich_GARP_pct"] + dy_c),
            fontsize=7.8,
        )
    ax3c.set_ylim(14.5, 32.8)
    ax3c.set_xlabel("Representative DNA GC Content (%)", fontsize=9.5)
    ax3c.set_ylabel("Cumulative Amino Acid Frequency (%)", fontsize=9.5)
    ax3c.set_title("C. DNA GC% vs. Amino Acid Usage\n(Week 8 Ex 8.6 Exploratory n = 5)", fontsize=10)
    ax3c.grid(True, linestyle="--", alpha=0.3)
    ax3c.legend(fontsize=7.5, loc="upper left", frameon=True)

    fig3.tight_layout()
    fig3.savefig(os.path.join(fig_dir, "fig3_protein_properties_and_gc_effect.png"), dpi=300)
    fig3.savefig(os.path.join(fig_dir, "fig3_protein_properties_and_gc_effect.svg"), metadata={"Date": None})
    plt.close(fig3)

    print("Completed Pandas tabular integration & Matplotlib scientific figure generation:")
    print("  Saved: results/representative_dna_protein_summary.csv")
    print("  Saved: results/cluster_candidates_pandas_summary.csv")
    print("  Saved: results/gc_vs_protein_correlations.csv")
    print("  Saved: results/python_session_info.txt")
    print("  Saved: results/figures/fig1..fig3 (.png & .svg)")


if __name__ == "__main__":
    main()
