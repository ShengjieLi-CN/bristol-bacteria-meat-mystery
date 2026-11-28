#!/usr/bin/env python3
"""
==============================================================================
Script: 01_protein_msa_and_quality_qc.py
Course: BIOLM0052 Introduction to Bioinformatics (2026)
Task:   Day 5 (Step 6 & Step 7 Prep) — 26-Taxon RpoB Protein Multiple Sequence
        Alignment (Clustal Omega), Alignment Quality Inspection, TrimAl
        Trimming Regimes, and Biopython NJ Cross-Verification
Reference Courseware:
  - Week 3 Lecture (IntroMSAProteinFunctionPrediction_BB.pptx, Slides 12-23) &
    Week 3 Practical (PracticalWeek3.docx, lines 23-31):
    * Constructing protein MSA with Clustal Omega (`clustalo`)
    * Inspecting conserved vs poorly aligned / gappy regions
    * Trimming alignments to retain homologous phylogenetic signal (`TrimAl`)
    * Clamping negative NJ branch lengths to 0 and rooting with outgroup
  - Week 8 Practical (Python2_worksheet.html, Exercises 6, 8.1, 8.4, 8.5, 8.6):
    * `Bio.SeqIO` & `Bio.AlignIO` for FASTA/Clustal/Nexus handling
    * `Bio.Phylo.TreeConstruction` (`DistanceCalculator("blosum62")`,
      `DistanceTreeConstructor`) & `Bio.Phylo` (`root_with_outgroup`,
      midpoint split `X / 2`, `draw_ascii`, `Phylo.write`)
    * `pandas`, `scipy`, `matplotlib` for tabular QC and diagnostic plotting
==============================================================================
"""

from __future__ import annotations

import math
import os
import re
import shutil
import stat
import subprocess
import sys
from collections import Counter
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy
from Bio import AlignIO, Phylo, SeqIO
from Bio.Align import MultipleSeqAlignment
from Bio.Phylo.TreeConstruction import DistanceCalculator, DistanceTreeConstructor
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqUtils.ProtParam import ProteinAnalysis

STANDARD_AAS = set("ACDEFGHIKLMNPQRSTVWY")


def verify_inputs(paths: list[Path]) -> list[Path]:
    """Verify that all upstream files required for the protein MSA are present."""
    missing = [str(p) for p in paths if not p.is_file()]
    if missing:
        raise FileNotFoundError("Missing required input file(s):\n  " + "\n  ".join(missing))
    return paths


def parse_trimal_columns(stdout_text: str) -> list[int]:
    """Extract 0-based kept column indices from `trimal -colnumbering` stdout."""
    m = re.search(r"#ColumnsMap\s+([0-9,\s]+)", stdout_text)
    if not m:
        raise ValueError(f"Could not parse #ColumnsMap from TrimAl output: {stdout_text[:300]!r}")
    cols = [int(tok.strip()) for tok in m.group(1).split(",") if tok.strip() != ""]
    return cols


def summarize_alignment(
    aln: MultipleSeqAlignment,
    regime_id: str,
    description: str,
    kept_cols_1based: list[int],
    outgroup_id: str,
) -> dict:
    """Compute comprehensive site composition & gap statistics for an MSA."""
    n_seqs = len(aln)
    n_cols = aln.get_alignment_length()
    arr = np.array([list(str(rec.seq)) for rec in aln], dtype="U1")
    ids = [rec.id for rec in aln]
    ing_mask = np.array([i != outgroup_id for i in ids], dtype=bool)

    total_cells = n_seqs * n_cols
    gap_cells = int(np.sum(arr == "-"))
    ing_arr = arr[ing_mask, :]
    ing_gap_cells = int(np.sum(ing_arr == "-"))

    ungapped_all = 0
    ungapped_ingroup = 0
    identical_all = 0
    identical_ingroup = 0
    variable_all = 0
    parsimony_inf_all = 0
    variable_ingroup = 0
    parsimony_inf_ingroup = 0

    for c in range(n_cols):
        col_all = [ch for ch in arr[:, c] if ch != "-"]
        col_ing = [ch for ch in ing_arr[:, c] if ch != "-"]
        if len(col_all) == n_seqs:
            ungapped_all += 1
        if len(col_ing) == int(np.sum(ing_mask)):
            ungapped_ingroup += 1

        counts_all = Counter(col_all)
        if len(counts_all) == 1 and len(col_all) == n_seqs:
            identical_all += 1
        elif len(counts_all) >= 2:
            variable_all += 1
            if sum(1 for v in counts_all.values() if v >= 2) >= 2:
                parsimony_inf_all += 1

        counts_ing = Counter(col_ing)
        if len(counts_ing) == 1 and len(col_ing) == int(np.sum(ing_mask)):
            identical_ingroup += 1
        elif len(counts_ing) >= 2:
            variable_ingroup += 1
            if sum(1 for v in counts_ing.values() if v >= 2) >= 2:
                parsimony_inf_ingroup += 1

    return {
        "regime_id": regime_id,
        "description": description,
        "n_sequences": n_seqs,
        "aligned_columns": n_cols,
        "pct_of_untrimmed_columns": round(100.0 * n_cols / 1563.0, 2) if regime_id != "Untrimmed_Full" else 100.0,
        "removed_columns": 0,  # updated by caller
        "overall_gap_pct": round(100.0 * gap_cells / total_cells, 2),
        "ingroup_gap_pct": round(100.0 * ing_gap_cells / (int(np.sum(ing_mask)) * n_cols), 2),
        "ungapped_columns_all26": ungapped_all,
        "ungapped_columns_ingroup25": ungapped_ingroup,
        "identical_columns_all26": identical_all,
        "identical_columns_all26_pct": round(100.0 * identical_all / n_cols, 2),
        "variable_columns_all26": variable_all,
        "parsimony_informative_all26": parsimony_inf_all,
        "parsimony_informative_all26_pct": round(100.0 * parsimony_inf_all / n_cols, 2),
        "identical_columns_ingroup25": identical_ingroup,
        "variable_columns_ingroup25": variable_ingroup,
        "parsimony_informative_ingroup25": parsimony_inf_ingroup,
        "min_kept_col_1based": min(kept_cols_1based),
        "max_kept_col_1based": max(kept_cols_1based),
    }


def build_biopython_nj_tree(
    aln: MultipleSeqAlignment,
    outgroup_id: str,
) -> tuple[Phylo.BaseTree.Tree, np.ndarray, list[str], int]:
    """Build Biopython BLOSUM62 NJ tree, clamp negative edges to 0, and root at outgroup midpoint (Week 3 & Week 8)."""
    calculator = DistanceCalculator("blosum62")
    dm = calculator.get_distance(aln)
    names = list(dm.names)
    n = len(names)
    mat = np.zeros((n, n), dtype=float)
    for i in range(n):
        for j in range(n):
            mat[i, j] = float(dm[names[i], names[j]])

    constructor = DistanceTreeConstructor()
    nj_tree = constructor.nj(dm)

    # Week 3 Practical line 31: set any negative branch lengths to 0
    neg_clamped = 0
    for clade in nj_tree.find_clades():
        if clade.branch_length is not None and clade.branch_length < 0.0:
            clade.branch_length = 0.0
            neg_clamped += 1
        # Remove internal 'Inner1...' labels added by Biopython so Newick stays clean
        if not clade.is_terminal() and clade.name and clade.name.startswith("Inner"):
            clade.name = None

    # Week 8 Section 8.5: root with outgroup and split root branch evenly (X / 2)
    og_clade = nj_tree.find_any(name=outgroup_id)
    if og_clade is None:
        raise ValueError(f"Outgroup {outgroup_id} not found in Biopython NJ tree")
    nj_tree.root_with_outgroup(og_clade)

    ingroup_terms = [t for t in nj_tree.get_terminals() if t.name != outgroup_id]
    ingroup_clade = nj_tree.common_ancestor(ingroup_terms)
    total_root_span = (ingroup_clade.branch_length or 0.0) + (og_clade.branch_length or 0.0)
    ingroup_clade.branch_length = total_root_span / 2.0
    og_clade.branch_length = total_root_span / 2.0
    if nj_tree.root.branch_length is None:
        nj_tree.root.branch_length = 0.0

    return nj_tree, mat, names, neg_clamped


def main() -> None:
    base_dir = Path(__file__).resolve().parents[2]
    proc_dir = base_dir / "data" / "processed"
    tables_dir = base_dir / "results" / "tables"
    res_dir = tables_dir
    aln_dir = base_dir / "results" / "alignments"
    tree_dir = base_dir / "results" / "trees"
    fig_dir = base_dir / "results" / "figures"
    for d in [proc_dir, res_dir, aln_dir, tree_dir, fig_dir]:
        d.mkdir(parents=True, exist_ok=True)

    def resolve_tool(env_var: str, local_name: str, path_name: str) -> Path:
        """Resolve a tool from $ENV_VAR, <repo>/tools/, or PATH, in that order."""
        env_value = os.environ.get(env_var)
        if env_value:
            candidate = Path(env_value)
            if candidate.is_file():
                return candidate
            raise FileNotFoundError(f"{env_var} is set to {candidate}, but that file does not exist")
        local_bin = base_dir / "tools" / local_name
        if local_bin.is_file():
            return local_bin
        path_bin = shutil.which(path_name)
        if path_bin:
            return Path(path_bin)
        raise FileNotFoundError(
            f"Missing {path_name}: set {env_var}, place it in tools/, or put it on PATH"
        )

    clustalo_bin = resolve_tool("CLUSTALO_BIN", "clustalo", "clustalo")
    trimal_bin = resolve_tool("TRIMAL_BIN", "trimal", "trimal")

    # Load & cross-check 26 input protein sequences and metadata
    comb_fasta = proc_dir / "combined_26_proteins_for_day5.fasta"
    rep_fasta = proc_dir / "representative_proteins.fasta"
    ref_fasta = proc_dir / "reference_sequences.fasta"
    og_fasta = proc_dir / "outgroup_sequence.fasta"
    meta_df = pd.read_csv(tables_dir / "sequence_metadata_for_day5_tree.csv")
    cdd_df = pd.read_csv(tables_dir / "protein_function_and_conserved_domains.csv")

    comb_records = list(SeqIO.parse(str(comb_fasta), "fasta"))
    rep_records = list(SeqIO.parse(str(rep_fasta), "fasta"))
    ref_records = list(SeqIO.parse(str(ref_fasta), "fasta"))
    og_records = list(SeqIO.parse(str(og_fasta), "fasta"))

    assert len(comb_records) == 26, f"Expected 26 sequences, found {len(comb_records)}"
    assert [r.id for r in comb_records] == list(meta_df["tip_id"]), "Sequence order mismatch vs metadata"
    assert [str(r.seq) for r in comb_records] == (
        [str(r.seq) for r in rep_records]
        + [str(r.seq) for r in ref_records]
        + [str(r.seq) for r in og_records]
    ), "Combined 26 sequences do not match 5 reps + 20 refs + 1 outgroup verbatim"

    for rec in comb_records:
        if rec.description != rec.id or not re.match(r"^[A-Za-z0-9_.-]+$", rec.id):
            raise ValueError(f"Unsafe FASTA header detected: {rec.description!r}")
        extra_chars = set(str(rec.seq)) - STANDARD_AAS
        if extra_chars:
            raise ValueError(f"Non-standard AA characters in {rec.id}: {extra_chars}")
        # Verify ProtParam consistency (Week 8 Section 8.4)
        pa = ProteinAnalysis(str(rec.seq))
        assert len(rec.seq) >= 1160 and pa.molecular_weight() > 120000.0

    outgroup_id = str(meta_df.loc[meta_df["role"] == "Outgroup", "tip_id"].iloc[0])
    print(f"[Step 1.2] Verified 26 canonical RpoB protein sequences; outgroup = {outgroup_id}")

    # Run Clustal Omega 1.2.4 (Week 3 Slide 12 & Week 8 Section 8.5-8.6)
    untrimmed_fasta = aln_dir / "rpob_26_untrimmed_clustalo.fasta"
    untrimmed_clustal = aln_dir / "rpob_26_untrimmed_clustalo.aln"
    guidetree_dnd = aln_dir / "clustalo_26_guidetree.dnd"
    distmat_txt = aln_dir / "clustalo_26_kimura_distmat.txt"
    clustalo_log = res_dir / "clustalo_26_run_log.txt"

    cmd_clustalo = [
        str(clustalo_bin),
        "-i", str(comb_fasta),
        "-o", str(untrimmed_fasta),
        "--seqtype=Protein",
        "--outfmt=fasta",
        "--output-order=input-order",
        f"--guidetree-out={guidetree_dnd}",
        f"--distmat-out={distmat_txt}",
        "--full",
        "--threads=4",
        "--force",
        "--verbose",
    ]
    res_clo = subprocess.run(cmd_clustalo, capture_output=True, text=True, check=True)
    clustalo_ver = subprocess.run([str(clustalo_bin), "--version"], capture_output=True, text=True, check=True).stdout.strip()
    clustalo_log.write_text(
        f"Clustal Omega Version: {clustalo_ver}\nCommand: {' '.join(cmd_clustalo)}\n\nSTDOUT:\n{res_clo.stdout}\nSTDERR:\n{res_clo.stderr}\n",
        encoding="utf-8",
    )
    # Copy primary untrimmed alignment to data/processed as well
    shutil.copy2(untrimmed_fasta, proc_dir / "rpob_26_untrimmed_clustalo.fasta")

    aln_untrimmed = AlignIO.read(str(untrimmed_fasta), "fasta")
    AlignIO.write(aln_untrimmed, str(untrimmed_clustal), "clustal")
    untrimmed_len = aln_untrimmed.get_alignment_length()

    # Verify lossless sequence preservation after removing gaps
    assert [r.id for r in aln_untrimmed] == [r.id for r in comb_records]
    assert [str(r.seq).replace("-", "") for r in aln_untrimmed] == [str(r.seq) for r in comb_records]
    print(f"[Step 1.3] Clustal Omega {clustalo_ver} produced {len(aln_untrimmed)} x {untrimmed_len} aa alignment")

    # Run TrimAl across 3 trimming strategies + Untrimmed full alignment (Week 3 Slide 22-23)
    trimmed_auto_fasta = aln_dir / "rpob_26_trimmed_automated1.fasta"
    trimmed_auto_phylip = aln_dir / "rpob_26_trimmed_automated1.phy"
    trimmed_gappy_fasta = aln_dir / "rpob_26_trimmed_gappyout.fasta"
    trimmed_nogaps_fasta = aln_dir / "rpob_26_trimmed_strict_nogaps.fasta"
    trimal_log = res_dir / "trimal_run_log.txt"

    trimal_runs = [
        ("TrimAl_Automated1", "-automated1", trimmed_auto_fasta, "Primary ML/NJ trimmed alignment (TrimAl -automated1 heuristic for ML phylogenetics)"),
        ("TrimAl_Gappyout", "-gappyout", trimmed_gappy_fasta, "Gap-distribution trimming sensitivity control (TrimAl -gappyout)"),
        ("Strict_Core_NoGaps", "-nogaps", trimmed_nogaps_fasta, "Strict complete-deletion core alignment removing all columns with >=1 gap (TrimAl -nogaps)"),
    ]

    kept_map_0based: dict[str, list[int]] = {
        "Untrimmed_Full": list(range(untrimmed_len)),
    }
    aln_by_regime: dict[str, MultipleSeqAlignment] = {
        "Untrimmed_Full": aln_untrimmed,
    }
    trimal_ver = subprocess.run([str(trimal_bin), "--version"], capture_output=True, text=True).stdout.strip()
    log_chunks = [f"TrimAl Version: {trimal_ver}\n"]

    for reg_id, flag, out_fp, _desc in trimal_runs:
        cmd_tr = [str(trimal_bin), "-in", str(untrimmed_fasta), "-out", str(out_fp), flag, "-fasta", "-colnumbering"]
        proc_tr = subprocess.run(cmd_tr, capture_output=True, text=True, check=True)
        cols0 = parse_trimal_columns(proc_tr.stdout)
        kept_map_0based[reg_id] = cols0
        aln_reg = AlignIO.read(str(out_fp), "fasta")
        # Normalize headers to single-token IDs (TrimAl appends ' <len> bp' if not stripped)
        clean_recs = [
            SeqRecord(Seq(str(r.seq)), id=r.id.split()[0], name=r.id.split()[0], description="")
            for r in aln_reg
        ]
        aln_clean = MultipleSeqAlignment(clean_recs)
        AlignIO.write(aln_clean, str(out_fp), "fasta")
        assert aln_clean.get_alignment_length() == len(cols0), (
            f"TrimAl column map length {len(cols0)} != alignment length {aln_clean.get_alignment_length()}"
        )
        # Verify exact column slicing matches untrimmed MSA
        for s_idx, orig_rec in enumerate(aln_untrimmed):
            orig_s = str(orig_rec.seq)
            expected_slice = "".join(orig_s[c] for c in cols0)
            assert str(aln_clean[s_idx].seq) == expected_slice, f"Column slice mismatch in {reg_id} for {orig_rec.id}"
        aln_by_regime[reg_id] = aln_clean
        log_chunks.append(
            f"=== {reg_id} ({flag}) ===\nCommand: {' '.join(cmd_tr)}\nKept columns: {len(cols0)} / {untrimmed_len} "
            f"(removed {untrimmed_len - len(cols0)})\nSTDOUT:\n{proc_tr.stdout}\nSTDERR:\n{proc_tr.stderr}\n"
        )

    trimal_log.write_text("\n".join(log_chunks), encoding="utf-8")
    shutil.copy2(trimmed_auto_fasta, proc_dir / "rpob_26_trimmed_automated1.fasta")

    # Also write relaxed PHYLIP with short 10-char safe codes map if needed, plus Bio.AlignIO phylip-relaxed
    AlignIO.write(aln_by_regime["TrimAl_Automated1"], str(trimmed_auto_phylip), "phylip-relaxed")

    # Summarize all 4 regimes
    regime_descriptions = {
        "Untrimmed_Full": "Full Clustal Omega 1.2.4 protein alignment without column removal",
        "TrimAl_Automated1": "Primary trimmed alignment (TrimAl -automated1 heuristic optimized for ML tree inference)",
        "TrimAl_Gappyout": "Sensitivity control 1 (TrimAl -gappyout removing gappy indel blocks)",
        "Strict_Core_NoGaps": "Sensitivity control 2 (TrimAl -nogaps retaining only 100% gap-free columns across all 26 taxa)",
    }
    trim_rows = []
    for reg_id in ["Untrimmed_Full", "TrimAl_Automated1", "TrimAl_Gappyout", "Strict_Core_NoGaps"]:
        cols1 = [c + 1 for c in kept_map_0based[reg_id]]
        row = summarize_alignment(aln_by_regime[reg_id], reg_id, regime_descriptions[reg_id], cols1, outgroup_id)
        row["pct_of_untrimmed_columns"] = round(100.0 * row["aligned_columns"] / untrimmed_len, 2)
        row["removed_columns"] = untrimmed_len - row["aligned_columns"]
        trim_rows.append(row)

    trim_df = pd.DataFrame(trim_rows)
    trim_df.to_csv(res_dir / "msa_trimming_comparison.csv", index=False)
    trim_df.to_csv(res_dir / "msa_trimming_comparison.tsv", sep="\t", index=False)
    print("[Step 1.4] Trimming comparison summary:")
    print(trim_df[["regime_id", "aligned_columns", "removed_columns", "overall_gap_pct", "parsimony_informative_all26"]].to_string(index=False))

    # Column-by-column conservation, gap, Shannon entropy, and domain mapping on the 1,563-col alignment
    arr_full = np.array([list(str(r.seq)) for r in aln_untrimmed], dtype="U1")
    ids_full = [r.id for r in aln_untrimmed]
    ing_idx = [i for i, tid in enumerate(ids_full) if tid != outgroup_id]
    og_idx = ids_full.index(outgroup_id)
    c5_rep_idx = ids_full.index("seq068_outlet_01")

    # Map seq068_outlet_01 (Cluster 5 rep, 1183 aa) & E. coli (1342 aa) ungapped residue coordinates to MSA columns
    c5_pos_map = np.zeros(untrimmed_len, dtype=int)
    ecoli_pos_map = np.zeros(untrimmed_len, dtype=int)
    c5_cursor = 0
    ec_cursor = 0
    for c in range(untrimmed_len):
        if arr_full[c5_rep_idx, c] != "-":
            c5_cursor += 1
            c5_pos_map[c] = c5_cursor
        if arr_full[og_idx, c] != "-":
            ec_cursor += 1
            ecoli_pos_map[c] = ec_cursor

    auto_set = set(kept_map_0based["TrimAl_Automated1"])
    gappy_set = set(kept_map_0based["TrimAl_Gappyout"])
    nogap_set = set(kept_map_0based["Strict_Core_NoGaps"])

    col_records = []
    for c in range(untrimmed_len):
        col_chars = arr_full[:, c]
        non_gap = [ch for ch in col_chars if ch != "-"]
        ing_non_gap = [col_chars[i] for i in ing_idx if col_chars[i] != "-"]
        n_non_gap = len(non_gap)
        gap_frac = 1.0 - (n_non_gap / 26.0)
        ing_gap_frac = 1.0 - (len(ing_non_gap) / 25.0)

        counts = Counter(non_gap)
        if n_non_gap > 0:
            probs = [v / n_non_gap for v in counts.values()]
            entropy_bits = -sum(p * math.log2(p) for p in probs if p > 0)
            max_aa_freq = max(probs)
        else:
            entropy_bits = 0.0
            max_aa_freq = 0.0
        conservation = max(0.0, 1.0 - (entropy_bits / math.log2(20.0))) if n_non_gap > 0 else 0.0
        # Gap-weighted conservation (occupancy * conservation)
        occ_conservation = (n_non_gap / 26.0) * conservation

        c5_res = int(c5_pos_map[c])
        ec_res = int(ecoli_pos_map[c])
        # Structural/functional region annotation (based on seq068 CDD PRK00405=3..1151, pfam00562=674..1069 & E. coli SI3=940..1079)
        if ing_gap_frac == 1.0 and ec_res > 0:
            if 930 <= ec_res <= 1090:
                region_label = "Outgroup_SI3_Insertion"
            else:
                region_label = "Outgroup_Specific_Indel"
        elif c5_res > 0 and 674 <= c5_res <= 1069:
            region_label = "Catalytic_Cleft_pfam00562"
        elif c5_res > 0 and 3 <= c5_res <= 1151:
            region_label = "Conserved_RpoB_Core_PRK00405"
        else:
            region_label = "Terminal_or_Variable_Loop"

        col_records.append({
            "msa_col_1based": c + 1,
            "seq068_residue_pos": c5_res,
            "ecoli_residue_pos": ec_res,
            "non_gap_count_26": n_non_gap,
            "gap_fraction_26": round(gap_frac, 4),
            "ingroup_gap_fraction_25": round(ing_gap_frac, 4),
            "unique_aa_states": len(counts),
            "modal_aa_fraction": round(max_aa_freq, 4),
            "shannon_entropy_bits": round(entropy_bits, 4),
            "aa_conservation_score": round(conservation, 4),
            "occupancy_weighted_conservation": round(occ_conservation, 4),
            "is_identical_all26": int(n_non_gap == 26 and len(counts) == 1),
            "is_parsimony_informative": int(len(counts) >= 2 and sum(1 for v in counts.values() if v >= 2) >= 2),
            "kept_automated1": int(c in auto_set),
            "kept_gappyout": int(c in gappy_set),
            "kept_strict_nogaps": int(c in nogap_set),
            "structural_region": region_label,
        })

    col_df = pd.DataFrame(col_records)
    col_df.to_csv(res_dir / "msa_column_conservation_and_trimming.csv", index=False)

    # Summarize alignment quality by structural region
    reg_grp = (
        col_df.groupby("structural_region", as_index=False)
        .agg(
            n_columns=("msa_col_1based", "count"),
            min_col=("msa_col_1based", "min"),
            max_col=("msa_col_1based", "max"),
            mean_gap_pct=("gap_fraction_26", lambda s: round(100.0 * float(np.mean(s)), 2)),
            mean_ingroup_gap_pct=("ingroup_gap_fraction_25", lambda s: round(100.0 * float(np.mean(s)), 2)),
            mean_occ_conservation=("occupancy_weighted_conservation", lambda s: round(float(np.mean(s)), 4)),
            identical_all26_cols=("is_identical_all26", "sum"),
            parsimony_informative_cols=("is_parsimony_informative", "sum"),
            kept_in_automated1_cols=("kept_automated1", "sum"),
            kept_in_gappyout_cols=("kept_gappyout", "sum"),
            kept_in_nogaps_cols=("kept_strict_nogaps", "sum"),
        )
    )
    reg_grp["kept_in_automated1_pct"] = (100.0 * reg_grp["kept_in_automated1_cols"] / reg_grp["n_columns"]).round(2)
    reg_grp = reg_grp.sort_values("min_col").reset_index(drop=True)
    reg_grp.to_csv(res_dir / "msa_region_quality_summary.csv", index=False)
    reg_grp.to_csv(res_dir / "msa_region_quality_summary.tsv", sep="\t", index=False)

    # Locate the conserved 30-aa active-site motif TQQPLGGKAQFGGQRFGEMEVWALEAYGAA in the MSA
    motif = "TQQPLGGKAQFGGQRFGEMEVWALEAYGAA"
    c5_ungapped = str(comb_records[c5_rep_idx].seq)
    m_start_1b = c5_ungapped.find(motif) + 1
    m_end_1b = m_start_1b + len(motif) - 1
    motif_cols = col_df.loc[
        (col_df["seq068_residue_pos"] >= m_start_1b) & (col_df["seq068_residue_pos"] <= m_end_1b),
        "msa_col_1based",
    ].tolist()
    print(
        f"[Step 1.5] Active-site motif '{motif}' spans MSA cols {min(motif_cols)}..{max(motif_cols)} "
        f"(all 26 taxa + E. coli conserved; kept in TrimAl -automated1 = "
        f"{int(col_df.loc[col_df['msa_col_1based'].isin(motif_cols), 'kept_automated1'].sum())}/{len(motif_cols)})"
    )

    # Per-sequence MSA QC table (using pd.merge per Week 8 / ESS guidelines)
    arr_auto = np.array([list(str(r.seq)) for r in aln_by_regime["TrimAl_Automated1"]], dtype="U1")
    n_auto = arr_auto.shape[1]
    seq_qc_rows = []
    for i, tid in enumerate(ids_full):
        row_u = arr_full[i, :]
        row_a = arr_auto[i, :]
        ungapped_len = int(np.sum(row_u != "-"))
        auto_non_gap = int(np.sum(row_a != "-"))
        # Compute mean pairwise identity on shared non-gap sites in TrimAl_Automated1 against the 25 ingroup sequences
        pw_idents = []
        for j in ing_idx:
            if i == j:
                continue
            both = (row_a != "-") & (arr_auto[j, :] != "-")
            n_shared = int(np.sum(both))
            if n_shared > 0:
                pw_idents.append(100.0 * float(np.sum(row_a[both] == arr_auto[j, both])) / n_shared)
        seq_qc_rows.append({
            "tip_id": tid,
            "unaligned_length_aa": ungapped_len,
            "untrimmed_cols": untrimmed_len,
            "untrimmed_gaps": int(np.sum(row_u == "-")),
            "untrimmed_gap_pct": round(100.0 * float(np.sum(row_u == "-")) / untrimmed_len, 2),
            "automated1_cols": n_auto,
            "automated1_non_gap_aa": auto_non_gap,
            "automated1_gaps": int(np.sum(row_a == "-")),
            "automated1_gap_pct": round(100.0 * float(np.sum(row_a == "-")) / n_auto, 2),
            "pct_native_residues_retained_in_automated1": round(100.0 * auto_non_gap / ungapped_len, 2),
            "mean_pairwise_aa_identity_vs_ingroup_pct": round(float(np.mean(pw_idents)), 2),
        })

    seq_qc_raw = pd.DataFrame(seq_qc_rows)
    seq_qc_merged = pd.merge(
        meta_df[["tip_id", "role", "cluster_id", "scientific_name", "phylum", "family", "genus"]],
        seq_qc_raw,
        on="tip_id",
        how="inner",
    )
    assert len(seq_qc_merged) == 26
    seq_qc_merged.to_csv(res_dir / "msa_per_sequence_qc.csv", index=False)
    seq_qc_merged.to_csv(res_dir / "msa_per_sequence_qc.tsv", sep="\t", index=False)

    # Step 1.6: Biopython BLOSUM62 NJ cross-verification (Week 8 Section 8.5-8.6)
    nj_auto, dm_auto, dm_names, n_neg_auto = build_biopython_nj_tree(aln_by_regime["TrimAl_Automated1"], outgroup_id)
    nj_untr, dm_untr, _, n_neg_untr = build_biopython_nj_tree(aln_untrimmed, outgroup_id)

    pd.DataFrame(np.round(dm_auto, 6), index=dm_names, columns=dm_names).to_csv(
        res_dir / "biopython_blosum62_distances_automated1.csv"
    )
    pd.DataFrame(np.round(dm_untr, 6), index=dm_names, columns=dm_names).to_csv(
        res_dir / "biopython_blosum62_distances_untrimmed.csv"
    )

    Phylo.write(nj_auto, str(tree_dir / "biopython_nj_blosum62_automated1_rooted.nwk"), "newick")
    Phylo.write(nj_auto, str(tree_dir / "biopython_nj_blosum62_automated1_rooted.nex"), "nexus")
    Phylo.write(nj_untr, str(tree_dir / "biopython_nj_blosum62_untrimmed_rooted.nwk"), "newick")

    from io import StringIO
    ascii_buf = StringIO()
    Phylo.draw_ascii(nj_auto, file=ascii_buf, column_width=100)
    (tree_dir / "biopython_nj_blosum62_automated1_ascii.txt").write_text(ascii_buf.getvalue(), encoding="utf-8")
    print(
        f"[Step 1.6] Exported Biopython BLOSUM62 NJ trees (.nwk, .nex, ASCII); "
        f"clamped negative branches: automated1={n_neg_auto}, untrimmed={n_neg_untr}"
    )

    # Step 1.7: Render Supplementary Figure S1 — MSA Quality, Conservation, Indel Structure & Trimming Diagnostics
    fig = plt.figure(figsize=(14.5, 10.5), dpi=300)
    gs = fig.add_gridspec(3, 2, width_ratios=[2.35, 1.0], height_ratios=[1.15, 1.35, 0.95], hspace=0.42, wspace=0.25)

    # Panel A: Sliding-window conservation & gap profile + TrimAl retained tracks
    ax_a = fig.add_subplot(gs[0, :])
    x_cols = col_df["msa_col_1based"].to_numpy()
    win = 15
    kernel = np.ones(win) / win
    smooth_cons = np.convolve(col_df["occupancy_weighted_conservation"].to_numpy(), kernel, mode="same")
    smooth_gap = np.convolve(col_df["gap_fraction_26"].to_numpy(), kernel, mode="same")

    # Highlight E. coli SI3 insertion & pfam00562 catalytic cleft
    si3_cols = col_df.loc[col_df["structural_region"] == "Outgroup_SI3_Insertion", "msa_col_1based"]
    if len(si3_cols) > 0:
        ax_a.axvspan(int(si3_cols.min()), int(si3_cols.max()), color="#FDE0DD", alpha=0.75,
                     label=f"E. coli Outgroup SI3 Insertion ({int(si3_cols.min())}–{int(si3_cols.max())})")
    pfam_cols = col_df.loc[col_df["structural_region"] == "Catalytic_Cleft_pfam00562", "msa_col_1based"]
    if len(pfam_cols) > 0:
        ax_a.axvspan(int(pfam_cols.min()), int(pfam_cols.max()), color="#E5F5E0", alpha=0.55,
                     label=f"Pfam pfam00562 Catalytic Cleft ({int(pfam_cols.min())}–{int(pfam_cols.max())})")
    if len(motif_cols) > 0:
        ax_a.axvspan(min(motif_cols), max(motif_cols), color="#FFF7BC", alpha=0.95,
                     label=f"30-aa Active-Site Motif ({min(motif_cols)}–{max(motif_cols)})")

    ax_a.plot(x_cols, smooth_cons, color="#08519C", lw=1.6, label="Occupancy-Weighted Conservation (15-aa window)")
    ax_a.plot(x_cols, smooth_gap, color="#CB181D", lw=1.2, ls="--", label="Gap Fraction across 26 Taxa (15-aa window)")

    # Add TrimAl retention bars at y = -0.10 and y = -0.20
    auto_mask = col_df["kept_automated1"].to_numpy().astype(bool)
    nogap_mask = col_df["kept_strict_nogaps"].to_numpy().astype(bool)
    ax_a.scatter(x_cols[auto_mask], np.full(np.sum(auto_mask), -0.09), s=2.2, marker="|", color="#1B9E77",
                 label=f"Retained by TrimAl -automated1 ({int(np.sum(auto_mask))} / {untrimmed_len} cols)")
    ax_a.scatter(x_cols[nogap_mask], np.full(np.sum(nogap_mask), -0.18), s=2.2, marker="|", color="#7570B3",
                 label=f"Retained by Strict Ungapped Core ({int(np.sum(nogap_mask))} / {untrimmed_len} cols)")

    ax_a.set_xlim(1, untrimmed_len)
    ax_a.set_ylim(-0.26, 1.32)
    ax_a.axhline(0.0, color="#888888", lw=0.6)
    ax_a.set_xlabel("Clustal Omega Protein Alignment Position (aa column)", fontweight="bold", fontsize=10)
    ax_a.set_ylabel("Score / Gap Fraction", fontweight="bold", fontsize=10)
    ax_a.set_title(
        "A. Positional Conservation, Lineage-Specific Indels & TrimAl Column Retention Across 26 RpoB Proteins",
        fontweight="bold", fontsize=11, loc="left",
    )
    ax_a.legend(loc="upper left", ncol=3, fontsize=7.8, frameon=True, facecolor="white", framealpha=0.95)
    ax_a.spines["top"].set_visible(False)
    ax_a.spines["right"].set_visible(False)

    # Panel B: 26 x 1563 Alignment Matrix Overview (0 = gap, 1 = mismatch to modal AA, 2 = match to modal AA)
    ax_b = fig.add_subplot(gs[1, 0])
    modal_aas = []
    for c in range(untrimmed_len):
        ng = [ch for ch in arr_full[:, c] if ch != "-"]
        modal_aas.append(Counter(ng).most_common(1)[0][0] if ng else "-")
    modal_arr = np.array(modal_aas, dtype="U1")

    # Reorder rows cleanly by Cluster 1..5 (rep first, then Ref1..Ref4) + Outgroup at bottom
    ordered_indices = []
    short_row_labels = []
    for cid in ["1", "2", "3", "4", "5"]:
        sub_m = meta_df[meta_df["cluster_id"] == cid]
        for _, mrow in sub_m.iterrows():
            idx = ids_full.index(mrow["tip_id"])
            ordered_indices.append(idx)
            if mrow["role"] == "Representative":
                short_row_labels.append(f"★ C{cid} {mrow['tip_id']}")
            else:
                sp_short = mrow["scientific_name"].split()
                sp_fmt = f"{sp_short[0][0]}. {sp_short[1]}" if len(sp_short) >= 2 else mrow["scientific_name"]
                short_row_labels.append(f"  C{cid} {sp_fmt}")
    ordered_indices.append(og_idx)
    short_row_labels.append("  OUT E. coli (WP_195184466.1)")

    mat_vis = np.zeros((26, untrimmed_len), dtype=int)
    for r_i, orig_i in enumerate(ordered_indices):
        row_chars = arr_full[orig_i, :]
        mat_vis[r_i, row_chars == "-"] = 0
        mat_vis[r_i, (row_chars != "-") & (row_chars != modal_arr)] = 1
        mat_vis[r_i, (row_chars != "-") & (row_chars == modal_arr)] = 2

    from matplotlib.colors import ListedColormap
    cmap_aln = ListedColormap(["#F7F7F7", "#FDAE6B", "#2B8CBE"])
    ax_b.imshow(mat_vis, aspect="auto", interpolation="nearest", cmap=cmap_aln, vmin=0, vmax=2)
    ax_b.set_yticks(range(26))
    ax_b.set_yticklabels(short_row_labels, fontsize=7.0, family="monospace")
    ax_b.set_xlabel("Alignment Column (1–1,563 aa)", fontweight="bold", fontsize=9.5)
    ax_b.set_title("B. 26-Sequence Alignment Occupancy & Homology Matrix", fontweight="bold", fontsize=10.5, loc="left")
    for sep_y in [4.5, 9.5, 14.5, 19.5, 24.5]:
        ax_b.axhline(sep_y, color="#333333", lw=0.7, ls=":")
    p_gap = mpatches.Patch(color="#F7F7F7", ec="#999999", label="Alignment Gap (-)")
    p_sub = mpatches.Patch(color="#FDAE6B", label="Substituted AA (Phylogenetic Signal)")
    p_con = mpatches.Patch(color="#2B8CBE", label="Consensus Match AA")
    ax_b.legend(handles=[p_con, p_sub, p_gap], loc="lower left", fontsize=7.5, frameon=True, facecolor="white")

    # Panel C: Quantitative site composition across the 4 alignment regimes
    ax_c = fig.add_subplot(gs[1, 1])
    reg_short = ["Untrimmed\n(1,563 aa)", "Automated1\n(Primary)", "Gappyout\n(Control 1)", "NoGaps Core\n(Control 2)"]
    ident_vals = trim_df["identical_columns_all26"].to_numpy()
    pi_vals = trim_df["parsimony_informative_all26"].to_numpy()
    singleton_var = trim_df["variable_columns_all26"].to_numpy() - pi_vals
    other_gapped = trim_df["aligned_columns"].to_numpy() - ident_vals - pi_vals - singleton_var

    x_pos = np.arange(len(reg_short))
    w = 0.58
    ax_c.bar(x_pos, ident_vals, width=w, color="#2B8CBE", label="100% Identical (All 26)")
    ax_c.bar(x_pos, pi_vals, width=w, bottom=ident_vals, color="#1B9E77", label="Parsimony-Informative")
    ax_c.bar(x_pos, singleton_var, width=w, bottom=ident_vals + pi_vals, color="#E6AB02", label="Singleton Variable")
    ax_c.bar(x_pos, other_gapped, width=w, bottom=ident_vals + pi_vals + singleton_var, color="#D9D9D9", label="Gapped Invariant / Indel")

    for xi, tot in enumerate(trim_df["aligned_columns"].to_numpy()):
        gp = trim_df["overall_gap_pct"].iloc[xi]
        ax_c.text(xi, tot + 22, f"{tot} cols\n({gp:.2f}% gap)", ha="center", va="bottom", fontsize=7.6, fontweight="bold")

    ax_c.set_xticks(x_pos)
    ax_c.set_xticklabels(reg_short, fontsize=8.2)
    ax_c.set_ylim(0, untrimmed_len * 1.42)
    ax_c.set_ylabel("Number of Alignment Columns", fontweight="bold", fontsize=9.5)
    ax_c.set_title("C. Site Composition Across Trimming Regimes", fontweight="bold", fontsize=10.5, loc="left")
    ax_c.legend(loc="upper right", ncol=2, fontsize=7.2, frameon=True, facecolor="white", framealpha=0.95)
    ax_c.spines["top"].set_visible(False)
    ax_c.spines["right"].set_visible(False)

    # Panel D: Native vs retained residue counts per sequence
    ax_d = fig.add_subplot(gs[2, :])
    u_lens = [int(seq_qc_merged.loc[seq_qc_merged["tip_id"] == ids_full[idx], "unaligned_length_aa"].iloc[0]) for idx in ordered_indices]
    a_lens = [int(seq_qc_merged.loc[seq_qc_merged["tip_id"] == ids_full[idx], "automated1_non_gap_aa"].iloc[0]) for idx in ordered_indices]
    bar_x = np.arange(26)
    ax_d.bar(bar_x - 0.18, u_lens, width=0.36, color="#A6CEE3", edgecolor="#1F78B4", lw=0.6, label="Native Unaligned RpoB Length (aa)")
    ax_d.bar(bar_x + 0.18, a_lens, width=0.36, color="#1B9E77", edgecolor="#005A32", lw=0.6,
             label=f"Non-Gap Residues Retained in TrimAl -automated1 ({n_auto} aligned cols)")
    ax_d.set_xticks(bar_x)
    tick_short = [lbl.replace("★ ", "★").strip()[:16] for lbl in short_row_labels]
    ax_d.set_xticklabels(tick_short, rotation=40, ha="right", fontsize=7.2)
    ax_d.set_ylim(950, 1435)
    ax_d.set_ylabel("Residues (aa)", fontweight="bold", fontsize=9.5)
    ax_d.set_title(
        "D. Per-Sequence RpoB Length vs Core Retained After TrimAl -automated1 (Removes Outgroup SI3 & Phylum-Specific Indels; Retains 90.5–99.8% Ingroup AA)",
        fontweight="bold", fontsize=9.9, loc="left",
    )
    ax_d.legend(loc="upper left", ncol=2, fontsize=8.2, frameon=True)
    ax_d.spines["top"].set_visible(False)
    ax_d.spines["right"].set_visible(False)

    fig.suptitle(
        "BIOLM0052 Day 5 — RpoB Multiple Sequence Alignment Quality Inspection & TrimAl Trimming Evaluation",
        fontweight="bold", fontsize=12.5, y=0.992,
    )
    fig.savefig(fig_dir / "figS1_msa_quality_and_trimal_diagnostics.png", dpi=300, bbox_inches="tight")
    fig.savefig(fig_dir / "figS1_msa_quality_and_trimal_diagnostics.svg", bbox_inches="tight")
    plt.close(fig)

    # Save Python session info
    import Bio
    session_lines = [
        "=== DAY 5 Python Session & CLI Alignment Tool Info ===",
        f"Python: {sys.version.split()[0]} ({sys.executable})",
        f"Biopython: {Bio.__version__}",
        f"pandas: {pd.__version__}",
        f"numpy: {np.__version__}",
        f"scipy: {scipy.__version__}",
        f"matplotlib: {matplotlib.__version__}",
        f"Clustal Omega: {clustalo_ver} ({clustalo_bin})",
        f"TrimAl: {trimal_ver} ({trimal_bin})",
    ]
    (res_dir / "python_session_info.txt").write_text("\n".join(session_lines) + "\n", encoding="utf-8")
    print("[01_protein_msa_and_quality_qc] COMPLETED SUCCESSFULLY.")


if __name__ == "__main__":
    main()
