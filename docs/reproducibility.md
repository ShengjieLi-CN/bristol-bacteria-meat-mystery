# Reproducibility verification

- **Date:** 2026-11-28
- **Repository:** https://github.com/ShengjieLi-CN/bristol-bacteria-meat-mystery
- **Test type:** clean-room run from `data/raw/` only
- **Verdict:** PASS — all 14 pipeline stages complete and every scientific output is reproduced.

## 1. What was tested

A copy of the repository was stripped of `.git/`, `results/` and `data/processed/`, leaving only the scripts, documentation and `data/raw/`. The pipeline was then run with:

```bash
unset CLUSTALO_BIN TRIMAL_BIN
export PATH="/path/to/clustalo-and-trimal/bin:$PATH"
export PYTHON="/path/to/venv/bin/python"     # installed from requirements.txt
export R_LIBS_USER="/path/to/R/library"
bash scripts/run_all.sh
```

The Python environment was created from scratch with `python -m venv` and `pip install -r requirements.txt`. Clustal Omega and TrimAl were supplied only through `PATH`, not through `CLUSTALO_BIN`/`TRIMAL_BIN` and not through `tools/`, so the PATH fallback was exercised.

## 2. Environment

| Component | Version used |
|---|---|
| OS | Ubuntu 24.04 (WSL2) |
| Python | 3.12.3 |
| Biopython | 1.83 |
| pandas / NumPy / SciPy / Matplotlib | 3.1.1 / 2.5.5 / 1.18.1 / 3.11.2 |
| R | 4.3.3 |
| ape / cluster / phangorn / phytools | 5.8-1 / 2.1.6 / 2.12.1 / 2.5-2 |
| ggplot2 / gridExtra | 4.0.4 / 2.3.1 |
| treesurgeon | 0.1.0 (GitHub) |
| Clustal Omega | 1.2.4 |
| TrimAl | 1.5.rev1 |

## 3. Result of the comparison

| Category | Result |
|---|---|
| `data/processed/` (all FASTA/CSV) | byte-identical |
| Result tables (CSV/TSV, excluding logs) | byte-identical |
| DNA and protein alignments | byte-identical |
| Newick trees | byte-identical |
| PNG figures (15 files) | pixel-for-pixel identical |
| SVG/PDF figures | differ only in embedded creation metadata / matplotlib clip-path IDs |
| Nexus tree | differs only in the `[R-package APE, <timestamp>]` header |
| Logs | differ only in absolute paths, elapsed time and tool-version lines |

Key numbers reproduced exactly:

- 100 sequences → k = 5 clusters, mean silhouette **0.8123**
- representatives: `seq074_outlet_05`, `seq033_outlet_05`, `seq053_outlet_02`, `seq092_outlet_08`, `seq068_outlet_01`
- best model **LG+G4+I+F**, logL −14,704.31, **AIC 29,548.62**
- protein MSA: 26 sequences, 1,563 aa untrimmed → 1,169 aa after `-automated1`
- Cluster 5 = `seq068_outlet_01`, restricted to `outlet_01` and `outlet_02`

## 4. Defects found by the clean-room run and their fixes

1. **Unpinned Biopython (fatal).** `04_predict_orfs_translate.py` used `ProteinAnalysis.get_amino_acids_percent()`, removed in Biopython 1.88. The repository now pins `biopython==1.83` in `requirements.txt`, and the script supports both the old method and the new `amino_acids_percent` property.
2. **No PATH fallback in `08_protein_msa_trimming.py` (fatal).** The script only accepted `CLUSTALO_BIN`/`TRIMAL_BIN` or `tools/`. It now resolves tools from the environment variable, then `tools/`, then `PATH`, consistent with the README.
3. **No PATH fallback in `03_estimate_tree.R` (fatal).** The outgroup-sensitivity step calls Clustal Omega directly. The script now also resolves `clustalo` from `PATH`.
4. **Incorrect `treesurgeon` install instruction.** The README now states that `treesurgeon` is GitHub-only, gives `remotes::install_github("evo-palaeo/treesurgeon")`, and notes the `libuv1-dev` requirement. `install_r_deps.R` automates the CRAN part and the GitHub install.
5. **Non-regenerated artifacts.** The four historical day-level QC reports were moved from `results/` to `docs/reports/historical_qc/`, and the duplicate DNA guide tree was removed. Every remaining file under `results/` is produced by `scripts/run_all.sh`.

## 5. Reproducing this check

```bash
git clone https://github.com/ShengjieLi-CN/bristol-bacteria-meat-mystery.git repo
cp -a repo work
rm -rf work/.git work/results work/data/processed
mkdir -p work/results work/data/processed

python3 -m venv .venv
.venv/bin/pip install -r repo/requirements.txt
export PYTHON="$PWD/.venv/bin/python"
export R_LIBS_USER="/path/to/R/library"     # populated by install_r_deps.R
export PATH="/path/to/clustalo-and-trimal/bin:$PATH"

cd work && bash scripts/run_all.sh
```

A full run takes about 10 minutes on 16 cores; the 500-replicate ML bootstrap is the slowest step.
