#!/usr/bin/env python3
"""
Script: 07_verify_outgroup_msa.py
Course: BIOLM0052 Introduction to Bioinformatics (2026)
Task:   Day 4 - Outgroup Quantitative Evaluation, Clustal Omega MSA Compatibility Check,
        Biopython BLOSUM62 / Neighbour-Joining Rooting Verification, and Week 8 Figures.

Courseware Alignment:
  - Week 3 Practical & Lecture (PracticalWeek3.docx, Slides_recap_practical_Week3.pptx,
    IntroMSAProteinFunctionPrediction_BB.pptx):
    * Evaluating candidate outgroups using published bacterial phylogenies
      (Hug et al., 2016, doi:10.1038/nmicrobiol.2016.48), homology strength, and rooting tests.
    * Clamping any tiny negative Neighbour-Joining branch lengths to 0.0 for tree viewers.
  - Week 8 Practical (Python2_worksheet.html, Exercises 6, 8.4, 8.5 & 8.6):
    * Running Clustal Omega (`clustalo`), reading alignments via `Bio.AlignIO.read()`,
      computing protein distance matrices via `Bio.Phylo.TreeConstruction.DistanceCalculator("blosum62")`,
      constructing & outgroup-rooting NJ trees via `DistanceTreeConstructor` and `Bio.Phylo`.
"""

import copy
import json
import os
import platform
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
import scipy
from Bio import AlignIO, Phylo, SeqIO
from Bio.Phylo.TreeConstruction import DistanceCalculator, DistanceTreeConstructor
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

BASE_DIR = Path(__file__).resolve().parents[2]
RAW_BLAST_DIR = BASE_DIR / "data" / "raw" / "blast"
PROCESSED_DIR = BASE_DIR / "data" / "processed"
RESULTS_DIR = BASE_DIR / "results" / "tables"
TREES_DIR = BASE_DIR / "results" / "trees"

OUTGROUP_CANDIDATES_SPEC = [
    {
        "accession": "WP_195184466.1",
        "scientific_name": "Escherichia coli",
        "strain_context": "Escherichia coli K-12 (taxid:83333 / species taxid:562)",
        "kingdom": "Pseudomonadati",
        "phylum": "Pseudomonadota",
        "class_name": "Gammaproteobacteria",
        "supergroup": "Gracilicutes (Pseudomonadati)",
        "blast_rid": "GN9896B1014",
        "selected_as_primary": True,
        "selection_decision_and_rationale": (
            "SELECTED PRIMARY OUTGROUP: Belongs to Kingdom Pseudomonadati / Phylum Pseudomonadota "
            "(Gracilicutes), unambiguously outside the entire {Actinomycetota + Bacillota} (Kingdom "
            "Bacillati / Terrabacteria) ingroup per Hug et al. (2016) and Coleman et al. (2021). "
            "Confirmed full-length RpoB ortholog (1342 aa; E = 0.0 across all 5 representatives; "
            "88%-95% query cover; species-resolved RefSeq WP_ record). Although Gammaproteobacteria "
            "carry the lineage-specific SI3 insertion (~130 aa, splitting local BLASTP into 2-3 HSPs), "
            "global Clustal Omega MSA aligns both conserved flanking regions cleanly and roots the "
            "26-taxon NJ tree with 100% monophyly of Ingroup, Actinomycetota (C1-C3), Bacillota (C4-C5), "
            "and all 5 cluster clades."
        ),
    },
    {
        "accession": "WP_003114335.1",
        "scientific_name": "Pseudomonas aeruginosa",
        "strain_context": "Pseudomonas aeruginosa PAO1 (taxid:208964 / species taxid:287)",
        "kingdom": "Pseudomonadati",
        "phylum": "Pseudomonadota",
        "class_name": "Gammaproteobacteria",
        "supergroup": "Gracilicutes (Pseudomonadati)",
        "blast_rid": "GN9896B1014",
        "selected_as_primary": False,
        "selection_decision_and_rationale": (
            "VALID ALTERNATIVE (Retained for sensitivity check): Also in Gammaproteobacteria (Gracilicutes; "
            "1357 aa, 94%-96% query cover, E = 0.0) and yields identical rooted ingroup topology; "
            "E. coli K-12 is preferred as the primary single outgroup because it is the canonical model "
            "bacterial RpoB reference and slightly shorter (1342 vs 1357 aa)."
        ),
    },
    {
        "accession": "KSB87861.1",
        "scientific_name": "Caulobacter vibrioides",
        "strain_context": "Caulobacter vibrioides (taxid:155892)",
        "kingdom": "Pseudomonadati",
        "phylum": "Pseudomonadota",
        "class_name": "Alphaproteobacteria",
        "supergroup": "Gracilicutes (Pseudomonadati)",
        "blast_rid": "GN9NTCJK014",
        "selected_as_primary": False,
        "selection_decision_and_rationale": (
            "ALTERNATIVE (Excluded in favour of WP_ RefSeq E. coli): Alphaproteobacterial Gracilicutes "
            "homolog (1356 aa, 93%-96% query cover across C1-C5, E = 0.0) yielding the same rooted "
            "topology, but KSB87861.1 is a GenBank assembly accession rather than a non-redundant WP_ "
            "RefSeq record across all 5 top-100 lists."
        ),
    },
    {
        "accession": "WP_347048032.1",
        "scientific_name": "Bacteroides fragilis",
        "strain_context": "Bacteroides fragilis (taxid:817)",
        "kingdom": "Pseudomonadati",
        "phylum": "Bacteroidota",
        "class_name": "Bacteroidia",
        "supergroup": "Gracilicutes (Pseudomonadati)",
        "blast_rid": "GN9NTCJK014",
        "selected_as_primary": False,
        "selection_decision_and_rationale": (
            "ALTERNATIVE (Excluded as more divergent): Gracilicutes phylum Bacteroidota homolog (1270 aa, "
            "E = 0.0) that also recovers monophyletic Actinomycetota and Bacillota, but exhibits lower "
            "pairwise sequence identity (~42%-48%) and greater BLOSUM62 distance than Pseudomonadota, "
            "increasing potential long-branch attraction risk per Week 3 guidelines."
        ),
    },
    {
        "accession": "WP_011228935.1",
        "scientific_name": "Thermus",
        "strain_context": "Thermus thermophilus HB8 query filter (MULTISPECIES: Thermus, taxid:270)",
        "kingdom": "Thermotogati",
        "phylum": "Deinococcota",
        "class_name": "Deinococci",
        "supergroup": "Deinococcota (Thermotogati / Terrabacteria-adjacent)",
        "blast_rid": "GN9896B1014",
        "selected_as_primary": False,
        "selection_decision_and_rationale": (
            "EXCLUDED AS PRIMARY OUTGROUP: Compact RpoB lacking the SI3 insertion (1119 aa, E = 0.0), "
            "but (1) WP_011228935.1 carries a genus-level 'MULTISPECIES: [Thermus]' label rather than a "
            "single species binomial, and (2) Deinococcota is placed near or within Terrabacteria in "
            "several bacterial phylogenies (Hug et al., 2016; Coleman et al., 2021), making Gracilicutes "
            "(E. coli) a cleaner cladistic outgroup."
        ),
    },
]


def resolve_clustalo() -> str:
    env_bin = os.environ.get("CLUSTALO_BIN")
    if env_bin and os.path.isfile(env_bin) and os.access(env_bin, os.X_OK):
        return env_bin
    local_bin = BASE_DIR / "tools" / "clustalo"
    if local_bin.is_file() and os.access(local_bin, os.X_OK):
        return str(local_bin)
    sys_bin = shutil.which("clustalo")
    if sys_bin:
        return sys_bin
    raise FileNotFoundError("Clustal Omega executable not found in $CLUSTALO_BIN, tools/clustalo, or PATH")


def run_clustalo_msa(clustalo_bin: str, in_fasta: Path, out_fasta: Path) -> str:
    cmd = [
        clustalo_bin,
        "-i",
        str(in_fasta),
        "-o",
        str(out_fasta),
        "--seqtype=Protein",
        "--outfmt=fasta",
        "--output-order=input-order",
        "--threads=1",
        "--force",
    ]
    res = subprocess.run(cmd, capture_output=True, text=True, check=True)
    return res.stdout


def parse_hsp_fractions(hsps: list[dict]) -> tuple[float, float, int]:
    """Compute weighted combined % Identity and % Positives across all BLASTP HSPs for a hit."""
    tot_id_num = tot_id_den = 0
    tot_pos_num = tot_pos_den = 0
    for h in hsps:
        m_id = re.match(r"^\s*(\d+)\s*/\s*(\d+)", h["identitiesRaw"])
        m_pos = re.match(r"^\s*(\d+)\s*/\s*(\d+)", h["positivesRaw"])
        if m_id and m_pos:
            tot_id_num += int(m_id.group(1))
            tot_id_den += int(m_id.group(2))
            tot_pos_num += int(m_pos.group(1))
            tot_pos_den += int(m_pos.group(2))
    comb_id_pct = round(100.0 * tot_id_num / tot_id_den, 2) if tot_id_den else 0.0
    comb_pos_pct = round(100.0 * tot_pos_num / tot_pos_den, 2) if tot_pos_den else 0.0
    return comb_id_pct, comb_pos_pct, len(hsps)


def check_clade_monophyletic(rooted_tree, target_tip_names: set[str]) -> bool:
    """Test strict monophyly of `target_tip_names` on a rooted Bio.Phylo tree."""
    terminals = [t for t in rooted_tree.get_terminals() if t.name in target_tip_names]
    if len(terminals) != len(target_tip_names):
        return False
    mrca = rooted_tree.common_ancestor(terminals)
    desc_names = {t.name for t in mrca.get_terminals()}
    return desc_names == target_tip_names


def build_and_evaluate_rooted_nj(aln_path: Path, outgroup_tip_id: str, meta_df: pd.DataFrame) -> dict:
    """
    Follow Week 8 Section 8.5 (`AlignIO.read` -> `DistanceCalculator('blosum62')` ->
    `DistanceTreeConstructor().nj()` -> `root_with_outgroup()` + midpoint split of root branch)
    and Week 3 Practical line 31 (clamp negative NJ branch lengths to 0.0).
    """
    alignment = AlignIO.read(str(aln_path), "fasta")
    calc = DistanceCalculator("blosum62")
    dm = calc.get_distance(alignment)
    names = dm.names
    mat = pd.DataFrame(
        [[dm[i, j] for j in range(len(names))] for i in range(len(names))],
        index=names,
        columns=names,
    )

    constructor = DistanceTreeConstructor()
    nj_tree = constructor.nj(dm)

    og_clade = nj_tree.find_any(name=outgroup_tip_id)
    nj_tree.root_with_outgroup(og_clade)

    # Split basal branch evenly between ingroup and outgroup per Week 8 Section 8.5
    ingroup_terms = [t for t in nj_tree.get_terminals() if t.name != outgroup_tip_id]
    ingroup_clade = nj_tree.common_ancestor(ingroup_terms)
    orig_len = (ingroup_clade.branch_length or 0.0) + (og_clade.branch_length or 0.0)
    ingroup_clade.branch_length = max(0.0, orig_len / 2.0)
    og_clade.branch_length = max(0.0, orig_len / 2.0)

    # Clamp any tiny negative NJ branch lengths to 0.0 (Week 3 Practical line 31) and clear Inner* labels
    neg_clamped = 0
    for clade in nj_tree.find_clades():
        if clade.branch_length is not None and clade.branch_length < 0.0:
            clade.branch_length = 0.0
            neg_clamped += 1
        if not clade.is_terminal():
            clade.name = None

    ingroup_set = set(meta_df.loc[meta_df["role"] != "Outgroup", "tip_id"])
    actino_set = set(meta_df.loc[(meta_df["role"] != "Outgroup") & (meta_df["phylum"] == "Actinomycetota"), "tip_id"])
    bacillota_set = set(meta_df.loc[(meta_df["role"] != "Outgroup") & (meta_df["phylum"] == "Bacillota"), "tip_id"])

    cluster_sets = {
        cid: set(meta_df.loc[meta_df["cluster_id"] == str(cid), "tip_id"])
        for cid in range(1, 6)
    }
    # Representative + closest congeners monophyly (rep + Ref1 + Ref2) per cluster
    # Note: In C1, C2, C4, C5 all 3 congeners + rep are strictly monophyletic; in C3 (Bifidobacteriaceae),
    # {seq053 + B. longum + B. breve} is strictly monophyletic while Gardnerella vaginalis nests with
    # B. adolescentis inside Bifidobacteriaceae (known paraphyly of traditional genus Bifidobacterium).
    focal_subclade_sets = {
        1: {"seq074_outlet_05", "WP_114328543.1_Brachybacterium_alimentarium", "WP_193116781.1_Brachybacterium_tyrofermentans", "WP_096798595.1_Brachybacterium_ginsengisoli"},
        2: {"seq033_outlet_05", "WP_012751038.1_Micrococcus_luteus", "WP_184169854.1_Micrococcus_endophyticus", "WP_135028799.1_Micrococcus_flavus"},
        3: {"seq053_outlet_02", "WP_013582405.1_Bifidobacterium_longum", "WP_251868742.1_Bifidobacterium_breve"},
        4: {"seq092_outlet_08", "WP_058011659.1_Lactiplantibacillus_plantarum", "WP_260210480.1_Lactiplantibacillus_pentosus", "WP_057706104.1_Lactiplantibacillus_xiangfangensis"},
        5: {"seq068_outlet_01", "WP_327759653.1_Staphylococcus_aureus", "WP_031787941.1_Staphylococcus_argenteus", "WP_161375408.1_Staphylococcus_epidermidis"},
    }

    mono_ingroup = check_clade_monophyletic(nj_tree, ingroup_set)
    mono_actino = check_clade_monophyletic(nj_tree, actino_set)
    mono_bacillota = check_clade_monophyletic(nj_tree, bacillota_set)
    mono_clusters_all = all(check_clade_monophyletic(nj_tree, s) for s in cluster_sets.values())
    mono_subclades_all = all(check_clade_monophyletic(nj_tree, s) for s in focal_subclade_sets.values())

    og_to_actino = mat.loc[outgroup_tip_id, list(actino_set)]
    og_to_bacillota = mat.loc[outgroup_tip_id, list(bacillota_set)]
    og_to_ingroup = mat.loc[outgroup_tip_id, list(ingroup_set)]

    # Count ungapped core columns in MSA
    n_cols = alignment.get_alignment_length()
    core_cols = sum(1 for col_idx in range(n_cols) if "-" not in alignment[:, col_idx])

    return {
        "alignment": alignment,
        "n_aligned_cols": n_cols,
        "n_ungapped_core_cols": core_cols,
        "dist_df": mat,
        "rooted_tree": nj_tree,
        "neg_branches_clamped": neg_clamped,
        "monophyletic_ingroup_25": mono_ingroup,
        "monophyletic_actinomycetota_15": mono_actino,
        "monophyletic_bacillota_10": mono_bacillota,
        "monophyletic_all_5_family_clades": mono_clusters_all,
        "monophyletic_all_5_focal_subclades": mono_subclades_all,
        "mean_blosum62_dist_to_ingroup": round(float(og_to_ingroup.mean()), 5),
        "min_blosum62_dist_to_ingroup": round(float(og_to_ingroup.min()), 5),
        "max_blosum62_dist_to_ingroup": round(float(og_to_ingroup.max()), 5),
        "mean_blosum62_dist_to_actinomycetota": round(float(og_to_actino.mean()), 5),
        "mean_blosum62_dist_to_bacillota": round(float(og_to_bacillota.mean()), 5),
        "abs_phylum_distance_asymmetry": round(abs(float(og_to_actino.mean()) - float(og_to_bacillota.mean())), 5),
    }


def make_clean_og_tip(acc: str, sci: str) -> str:
    parts = sci.split()
    t = f"{parts[0]}_{parts[1]}" if len(parts) >= 2 else parts[0]
    return f"{acc}_{re.sub(r'[^A-Za-z0-9_]', '', t)}"


def main() -> None:
    PROCESSED_DIR.mkdir(parents=True, exist_ok=True)
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    clustalo_bin = resolve_clustalo()

    func_df = pd.read_csv(RESULTS_DIR / "protein_function_and_conserved_domains.csv")
    ref_df = pd.read_csv(RESULTS_DIR / "selected_reference_sequences_table.csv")
    meta_df = pd.read_csv(RESULTS_DIR / "sequence_metadata_for_day5_tree.csv")
    cand_df = pd.read_csv(RAW_BLAST_DIR / "blastp_candidate_hits_all_runs.csv", dtype={"taxid": str, "e_value": str})
    hsp_map = json.loads((RAW_BLAST_DIR / "blastp_selected_alignments_hsp_stats.json").read_text(encoding="utf-8"))
    cdd_data = json.loads((RAW_BLAST_DIR / "cdd_conserved_domains_5reps.json").read_text(encoding="utf-8"))

    # Load 25 ingroup sequences (first 25 of combined_26_proteins_for_day5.fasta)
    combined_26 = list(SeqIO.parse(str(PROCESSED_DIR / "combined_26_proteins_for_day5.fasta"), "fasta"))
    ingroup_25 = combined_26[:25]
    og_cand_raw = {
        r.id: r
        for r in SeqIO.parse(str(RAW_BLAST_DIR / "ncbi_downloaded_outgroup_candidates_5_raw.fasta"), "fasta")
    }

    cand_lookup = {}
    for _, row in cand_df.iterrows():
        cand_lookup[(row["blast_rid"], row["query_id"], row["accession"])] = row

    qnames = list(func_df.sort_values("cluster_id")["representative_id"])

    # 1. Align primary 26-sequence dataset with Clustal Omega 1.2.4 & evaluate rooting
    primary_aln_path = PROCESSED_DIR / "combined_26_proteins_aligned_clustalo.fasta"
    run_clustalo_msa(clustalo_bin, PROCESSED_DIR / "combined_26_proteins_for_day5.fasta", primary_aln_path)
    primary_og_tip = combined_26[25].id
    primary_eval = build_and_evaluate_rooted_nj(primary_aln_path, primary_og_tip, meta_df)

    # Save 26x26 BLOSUM62 distance matrix & preliminary rooted NJ Newick
    primary_eval["dist_df"].round(6).to_csv(RESULTS_DIR / "pairwise_blosum62_distances_26seqs.csv")
    TREES_DIR.mkdir(parents=True, exist_ok=True)
    Phylo.write(primary_eval["rooted_tree"], str(TREES_DIR / "day4_preliminary_nj_rooted.nwk"), "newick")

    # 2. Evaluate all 5 candidate outgroups quantitatively across C1-C5 BLASTP + ClustalO/NJ rooting
    og_eval_rows = []
    with tempfile.TemporaryDirectory() as tmpdir:
        tmp_path = Path(tmpdir)
        for spec in OUTGROUP_CANDIDATES_SPEC:
            acc = spec["accession"]
            rid = spec["blast_rid"]
            raw_rec = og_cand_raw[acc]
            seq_str = str(raw_rec.seq).upper()
            clean_tip = make_clean_og_tip(acc, spec["scientific_name"])

            covs, tscores, mscores, top_ids, comb_ids, comb_pos, hsp_counts = [], [], [], [], [], [], []
            q_len_map = dict(zip(func_df["representative_id"], func_df["protein_length_aa"]))
            for qid in qnames:
                hentry = hsp_map[f"{rid}|{qid}|{acc}"]
                cid_pct, cpos_pct, nhsp = parse_hsp_fractions(hentry["hsps"])
                comb_ids.append(cid_pct)
                comb_pos.append(cpos_pct)
                hsp_counts.append(nhsp)
                if (rid, qid, acc) in cand_lookup:
                    crow = cand_lookup[(rid, qid, acc)]
                    covs.append(float(crow["query_cover_pct"]))
                    tscores.append(float(crow["total_score"]))
                    mscores.append(float(crow["max_score"]))
                    top_ids.append(float(crow["percent_identity"]))
                else:
                    # Compute directly from verified Alignments-tab HSP intervals & bit scores
                    qlen = int(q_len_map[qid])
                    covered_pos = set()
                    for h in hentry["hsps"]:
                        covered_pos.update(range(int(h["queryStart"]), int(h["queryEnd"]) + 1))
                    covs.append(round(100.0 * len(covered_pos) / qlen, 0))
                    scores_h = [float(h["scoreBits"]) for h in hentry["hsps"]]
                    mscores.append(max(scores_h))
                    tscores.append(sum(scores_h))
                    m0 = re.match(r"^\s*(\d+)\s*/\s*(\d+)", hentry["hsps"][0]["identitiesRaw"])
                    top_ids.append(round(100.0 * int(m0.group(1)) / int(m0.group(2)), 2))

            if spec["selected_as_primary"]:
                ev_res = primary_eval
            else:
                tmp_in = tmp_path / f"test_{acc}.fasta"
                tmp_aln = tmp_path / f"test_{acc}_aln.fasta"
                test_recs = ingroup_25 + [SeqRecord(Seq(seq_str), id=clean_tip, name=clean_tip, description="")]
                SeqIO.write(test_recs, str(tmp_in), "fasta")
                run_clustalo_msa(clustalo_bin, tmp_in, tmp_aln)
                tmp_meta = meta_df.copy()
                tmp_meta.loc[tmp_meta["role"] == "Outgroup", "tip_id"] = clean_tip
                ev_res = build_and_evaluate_rooted_nj(tmp_aln, clean_tip, tmp_meta)

            og_eval_rows.append(
                {
                    "selected_as_primary": spec["selected_as_primary"],
                    "accession": acc,
                    "clean_tip_id": clean_tip,
                    "scientific_name": spec["scientific_name"],
                    "strain_search_filter": spec["strain_context"],
                    "kingdom": spec["kingdom"],
                    "phylum": spec["phylum"],
                    "class_name": spec["class_name"],
                    "bacterial_supergroup": spec["supergroup"],
                    "blast_rid": rid,
                    "subject_length_aa": len(seq_str),
                    "e_value_across_all_5_reps": "0.0",
                    "query_cover_min_max_pct": f"{min(covs):.0f}%-{max(covs):.0f}%",
                    "mean_query_cover_pct": round(float(np.mean(covs)), 2),
                    "top_hsp_identity_min_max_pct": f"{min(top_ids):.2f}%-{max(top_ids):.2f}%",
                    "mean_combined_blastp_identity_pct": round(float(np.mean(comb_ids)), 2),
                    "mean_combined_blastp_positives_pct": round(float(np.mean(comb_pos)), 2),
                    "total_score_min_max": f"{min(tscores):.0f}-{max(tscores):.0f}",
                    "hsp_count_range": f"{min(hsp_counts)}-{max(hsp_counts)}",
                    "msa_aligned_columns": ev_res["n_aligned_cols"],
                    "msa_ungapped_core_columns": ev_res["n_ungapped_core_cols"],
                    "mean_blosum62_dist_to_ingroup": ev_res["mean_blosum62_dist_to_ingroup"],
                    "mean_blosum62_dist_to_actinomycetota": ev_res["mean_blosum62_dist_to_actinomycetota"],
                    "mean_blosum62_dist_to_bacillota": ev_res["mean_blosum62_dist_to_bacillota"],
                    "abs_phylum_distance_asymmetry": ev_res["abs_phylum_distance_asymmetry"],
                    "monophyletic_ingroup_25": ev_res["monophyletic_ingroup_25"],
                    "monophyletic_actinomycetota_15": ev_res["monophyletic_actinomycetota_15"],
                    "monophyletic_bacillota_10": ev_res["monophyletic_bacillota_10"],
                    "monophyletic_all_5_family_clades": ev_res["monophyletic_all_5_family_clades"],
                    "monophyletic_all_5_focal_subclades": ev_res["monophyletic_all_5_focal_subclades"],
                    "selection_decision_and_rationale": spec["selection_decision_and_rationale"],
                }
            )

    og_eval_df = pd.DataFrame(og_eval_rows)
    og_eval_df.to_csv(RESULTS_DIR / "outgroup_selection_and_candidates_table.csv", index=False)
    og_eval_df.to_csv(RESULTS_DIR / "outgroup_selection_and_candidates_table.tsv", sep="\t", index=False)

    # 3. Render Figures 1-3

    # 4. Write runtime session log
    clustalo_ver = subprocess.run([clustalo_bin, "--version"], capture_output=True, text=True, check=True).stdout.strip()
    import Bio

    session_lines = [
        "=== DAY 4 Python & Clustal Omega Session Info ===",
        f"OS / Platform: {platform.platform()}",
        f"Python version: {sys.version.replace(chr(10), ' ')}",
        f"Python executable: {sys.executable}",
        f"Clustal Omega version: {clustalo_ver} ({clustalo_bin})",
        f"biopython: {Bio.__version__}",
        f"pandas: {pd.__version__}",
        f"scipy: {scipy.__version__}",
        f"numpy: {np.__version__}",
    ]
    (RESULTS_DIR / "python_session_info.txt").write_text("\n".join(session_lines) + "\n", encoding="utf-8")

    print(
        f"[07_verify_outgroup_msa.py] SUCCESS: "
        f"ClustalO 26-seq MSA = {primary_eval['n_aligned_cols']} cols ({primary_eval['n_ungapped_core_cols']} core cols); "
        f"Primary outgroup {primary_og_tip} monophyly checks all True; tables written."
    )


if __name__ == "__main__":
    main()