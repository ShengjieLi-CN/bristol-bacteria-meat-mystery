# DAY 5 实验操作与参数实时记录日志（Manual Steps & Parameters Log）

* **课程**：BIOLM0052 Introduction to Bioinformatics (2026) — *Bristol Bacteria Meat Mystery*
* **任务阶段**：DAY 5（Step 6 & Step 7：26 条 RpoB 蛋白多序列比对、比对质量与 `TrimAl` 修剪评估、演化模型 AIC 优选、外群定根系统发育树估计、Bootstrap 分支支持度评估、第三张必需图绘制及各组分类判断与不确定性整理）
* **工作区路径**：`DAY5`
* **核心参考课件**：
  * **Week 3**：`IntroMSAProteinFunctionPrediction_BB.pptx`（Slides 4–34：同源蛋白 MSA、`ClustalOmega` 渐进式比对、比对图判读、`TrimAl` 修剪、有根树与外群定根、单系群、基因树 vs 物种树、NJ 与 ML 方法）、`PracticalWeek3.docx`（第 23–33 行：比对检查、修剪位点统计、负分支置零、比例尺含义、最低可靠分类阶元）、`Slides_recap_practical_Week3.pptx`（Slides 2–7）、`tree_thinking_tests.pdf`
  * **Week 5**：`R_Phylogenetics_worksheet.html`（Section 1.1 & Exercise 3.1–3.4：`ape`、`phangorn`、`phytools`、`treesurgeon`；NJ 建树、`root_node` 外群定根、`pml`/`optim.pml` 最大似然优化、`AIC` 模型比较、`bootstrap.pml` 与 `clade_support` 支持度映射、`cophylo` 拓扑对比）、`Phylogenetics_R.pptx`（Slides 8–14：`phylo` 对象结构、读写、定根与可视化）
  * **Week 8**：`Python2_worksheet.html`（Exercises 6, 8.1, 8.4, 8.5, 8.6：`Bio.SeqIO`、`Bio.AlignIO`、`DistanceCalculator("blosum62")`、`DistanceTreeConstructor`、`Bio.Phylo` 外群中点定根与 Newick/Nexus 导出、`pandas`、`matplotlib`）
  * **Embarrassingly Simple Stats (ESS)**：`Worked_examples_作业适用性分析.txt`（固定随机种子 `set.seed(2026)`、按唯一 ID 对齐表格、图形导出、`sessionInfo()` 与 `citation()` 记录）
* **记录日期**：2026-11-28

---

## 一、手动环境检查、缺失课件工具编译安装与只读数据归档记录（Chronological Manual Steps）

严格遵循验收标准 1（确保当天工作不影响上游与后续流程）与验收标准 2（分析所用的软件、Python 与 R 工具与课件一致，缺失工具自行本地安装配置），边操作边记录如下：

### 1.1 检查当前系统环境与定位缺失的课件工具
1. **检查已有工具**：
   * 系统中已安装 `Python 3.12.3`（系统级含 `biopython 1.83`）与 `R 4.3.3 (2024-02-29)`；上游 `DAY4/` 本地目录已有 `Clustal Omega 1.2.4` 及基础 R 包 `ape 5.8-1`、`ggplot2 4.0.4`、`gridExtra 2.3.1`、`cluster 2.1.6`。
2. **识别需补充安装配置的 Week 3 / Week 5 关键课件工具**：
   * **Week 3 课件（Slide 22）多序列比对修剪工具 `TrimAl`**：系统未预装 `trimal`。
   * **Week 5 课件（Section 1.1 & Exercise 3.3–3.4）系统发育核心 R 包**：本地 R 库尚未安装 **`phangorn`**（用于 `phyDat`、`dist.ml`、`pml`、`optim.pml`、`AIC`、`bootstrap.pml`、`RF.dist`）、**`phytools`**（用于 `reroot` 与 `cophylo` 对比 NJ 与 ML 树）以及课程讲师 Dr Joseph N. Keating 开发的配套包 **`treesurgeon`**（`evo-palaeo/treesurgeon`，提供课件原版 `root_node()` 与 `clade_support()`）。

### 1.2 本地免 Root 编译与安装配置步骤（完全隔离于 `DAY5/` 内）
```bash
# 1. 建立 DAY5 标准目录结构
DAY5_DIR="DAY5"
mkdir -p "$DAY5_DIR"/{bin,tools,r_lib,data/input,data/processed,scripts,results/figures,results/alignments,results/trees}

# 2. 部署 Clustal Omega 1.2.4 与基础 R 库，并创建继承 biopython 1.83 的虚拟环境
cp -a ../DAY4/bin/. "$DAY5_DIR/bin/"
cp -a ../DAY4/tools/. "$DAY5_DIR/tools/"
cp -a ../DAY4/r_lib/. "$DAY5_DIR/r_lib/"
python3 -m venv --system-site-packages "$DAY5_DIR/venv"
"$DAY5_DIR/venv/bin/pip" install pandas matplotlib scipy

# 3. 从官方源码编译安装 Week 3 Slide 22 推荐的比对修剪软件 TrimAl v1.5.rev1
git clone --depth 1 https://github.com/inab/trimal.git "$DAY5_DIR/tools/trimal_src"
make -C "$DAY5_DIR/tools/trimal_src/source" -j4
cp "$DAY5_DIR/tools/trimal_src/source/"{trimal,readal,statal} "$DAY5_DIR/bin/"
rm -rf "$DAY5_DIR/tools/trimal_src"
"$DAY5_DIR/bin/trimal" --version   # 输出: trimAl v1.5.rev1 build[2025-11-25]

# 4. 安装 Week 5 课件核心 R 包 phangorn (2.12.1)、phytools (2.5-2)、remotes (2.5.0) 及 evo-palaeo/treesurgeon (0.1.0)
# 注：Ubuntu 24.04 (noble) 无系统级 libuv-dev/cmake 时，通过 Posit Ubuntu noble 预编译二进制源安装 fs/TreeDist 等依赖，再源码编译安装 GitHub 上的 evo-palaeo/treesurgeon
R_LIBS_USER="$DAY5_DIR/r_lib" Rscript -e '
lib <- Sys.getenv("R_LIBS_USER")
.libPaths(c(lib, .libPaths()))
options(
  repos = c(P3M = "https://packagemanager.posit.co/cran/__linux__/noble/latest",
            CRAN = "https://cloud.r-project.org"),
  HTTPUserAgent = sprintf("R/%s R (%s)", getRversion(),
                          paste(getRversion(), R.version["platform"], R.version["arch"], R.version["os"])),
  Ncpus = 4
)
install.packages(c("remotes", "phangorn", "phytools"), lib = lib)
remotes::install_github("evo-palaeo/treesurgeon", lib = lib, upgrade = "never")
'
```

### 1.3 上游输入文件只读归档与零干扰隔离（`chmod 0444`）
* 将上游 `DAY2`（店铺 × 序列组计数/比例表、簇统计表）、`DAY3`（代表蛋白 FASTA 与代表序列表）及 `DAY4`（26 条合并蛋白 `combined_26_proteins_for_day5.fasta`、26 条分类标签元数据表、20 条参考序列明细表、RpoB 保守结构域表、5 条候选外群原始 FASTA 与比选表）共 **13 份上游文件**复制到 `DAY5/data/input/` 并全部设为 **`0444` 只读权限**，确保 `DAY5` 完全自包含且绝不修改 `DAY1`–`DAY4` 任何文件。

### 1.4 人工检视多序列比对、R 包交互细节与系统发育树版式校核记录
1. **人工与脚本联合检视 26 序列 RpoB 蛋白比对（Week 3 Practical 第 28–30 行）**：
   * 检视 `rpob_26_untrimmed_clustalo.aln` 与位点保守度曲线（`figS1`）确认：`Clustal Omega 1.2.4` 输出全长 **`1,563` 列**，其中 `pfam00562` 催化裂口区（列 `864–1,420`，平均空位率仅 `1.80%`）及 30 aa 活性中心基序 `TQQPLGGKAQFGGQRFGEMEVWALEAYGAA`（列 `1,411–1,440`）在全部 26 条序列（含大肠杆菌外群）中高度保守；而难以跨门对齐的高空位区主要集中在：① 外群 *E. coli* 特有的 **SI3（$\beta\text{i}9$）大型插入域**（列 `1,090–1,185` 等外群特异插入共 `250` 列，内群 25 条序列 100% 为空位）；② `Bacillota`（`C4, C5`）相较 `Actinomycetota`（`C1–C3`）在 N 端中段携带的门特异环区插入（约列 `440–550`）；③ N 端与 C 端极末端悬垂区。
   * 运行 `TrimAl -automated1` 与 `TrimAl -gappyout` 独立给出完全相同的修剪方案：**精确移除上述 `394` 列高空位/低同源置信度区段，保留 `1,169` 列高质量同源位点（占未修剪列数 `74.79%`）**，使整体空位率从 **`24.05%` 骤降至 `3.24%`**（内群空位率仅 `3.06%`），同时完整保留了 `393/393`（`100%`）的全保守列、`30/30` 催化活性基序列以及 `667/740`（`90.1%`）的简约信息位点。
2. **重要技术细节排查记录（`treesurgeon` 与 `phangorn` 方法名空间及单外群根分支支持度）**：
   * **S3 方法覆盖规避**：实测发现加载 `treesurgeon` 会间接加载 `TreeTools` 并覆盖 `phangorn` 的 `[.phyDat` 切片方法。为确保 `phangorn::bootstrap.pml()` 列重抽样 100% 使用原生 `phangorn` 实现，脚本在完成全部 `bootstrap.pml` 计算后再挂载 `library(treesurgeon)` 调用 `root_node()` 与 `clade_support()`。
   * **单外群根节点的二分支持度解释（Week 3 Slide 30）**：在单序列外群（*E. coli* `WP_195184466.1`）定根树上，25 条内群祖先节点与外群叶节点共享同一条无根末端边 `{25 内群} | {1 外群}`。在无根重抽样树集中该末端二分恒为 100% 存在，而内群单系性的生物学检验由多外群敏感性对照（替换为 *P. aeruginosa* 或 *B. fragilis*）以及内群首分叉（`Actinomycetota` 15 序列支 vs `Bacillota` 10 序列支，`100%` Bootstrap）共同确证。
3. **人工检视第三张必需图（`fig3_rooted_phylogenetic_tree`）排版优化**：
   * 首轮渲染检视发现属级（4 叶节点）与种复合群（3 叶节点）的 Bootstrap 数字存在轻微局部重叠，且 PDF 默认 Type1 字体对 `★` 符号产生编码警告。随后按分支层级将 5+ 叶节点（左上）、4 叶属节点（左下）、3 叶复合群节点（左上）与 2 叶代表姐妹对节点（右侧引导线空白走廊）错位排布，并改用 `grDevices::cairo_pdf()` 与原生 `grDevices::svg()` 导出，彻底消除重叠与字体警告。

---

## 二、全流程工具、核心参数与课件对应总表

| 分析环节 | 执行脚本 / 工具版本 | 关键参数与设定值 | 课件出处与方法学依据 |
| :--- | :--- | :--- | :--- |
| **Step 6.1 蛋白多序列比对 (MSA)** | `01_protein_msa_and_quality_qc.py`<br>`Clustal Omega 1.2.4` + `Bio.AlignIO` | `-i combined_26_proteins_for_day5.fasta -o rpob_26_untrimmed_clustalo.fasta --seqtype=Protein --outfmt=fasta --output-order=input-order --guidetree-out=... --distmat-out=... --full --threads=4 --force --verbose` | **Week 3 Slide 12–20 & Week 8 Ex 8.5–8.6**：基于成对距离引导树与 HMM profile 的标准渐进式蛋白同源比对，输出 `1,563` 列 |
| **Step 6.2 比对质量检查与修剪评估** | `01_protein_msa_and_quality_qc.py`<br>`TrimAl v1.5.rev1` | 主方案：`trimal -automated1 -colnumbering`（保留 `1,169` 列，移除 `394` 列）；<br>敏感性对照 1：`trimal -gappyout`（`1,169` 列）；<br>敏感性对照 2：`trimal -nogaps`（严格零空位核心 `1,038` 列）；<br>未修剪对照：`Untrimmed_Full`（`1,563` 列） | **Week 3 Slide 21–23 & Practical lines 25, 28–30**：移除外群 SI3 插入与对齐不确定末端，保留高信噪比同源系统发育信号并检验修剪敏感性 |
| **Step 7.1 Biopython 距离树交叉核验** | `01_protein_msa_and_quality_qc.py`<br>`Bio.Phylo` (`biopython 1.83`) | `DistanceCalculator("blosum62")` -> `DistanceTreeConstructor().nj(dm)` -> 负分支截断为 `0.0` -> `root_with_outgroup("WP_195184466.1_Escherichia_coli")` 并等分根枝 `X / 2` -> 导出 `.nwk`、`.nex` 与 ASCII 树 | **Week 3 Practical line 31 & Week 8 Section 8.5–8.6**：Python 平台独立复核 R 平台距离树拓扑 |
| **Step 7.2 R 距离法建树与 NJ Bootstrap** | `02_estimate_trees_bootstrap_and_plot_r.R`<br>`ape 5.8-1` + `phangorn 2.12.1` + `treesurgeon 0.1.0` | `phangorn::dist.ml(..., model = "Blosum62" / "LG")` + `ape::dist.aa()` -> `ape::nj()`（负枝置 `0`）-> `treesurgeon::root_node(..., OG)`；`set.seed(2026)` 运行 `ape::boot.phylo(..., B = 1000, mc.cores = 16)` | **Week 5 Exercise 3.1–3.2 & Slide 14**：快速距离法建树、外群中点定根及 1,000 次非参数 NJ Bootstrap |
| **Step 7.3 氨基酸演化模型 AIC 选择** | `02_estimate_trees_bootstrap_and_plot_r.R`<br>`phangorn 2.12.1` | 对比 12 种经验氨基酸替代模型：`Dayhoff`、`Blosum62`、`JTT`、`WAG`、`LG` 及其 `+G(4)`、`+G(4)+I`、`+G(4)+I+F`（`bf = baseFreq(pdat)`，`rearrangement = "NNI"`）；按 `AIC()` 最小准则动态选优 | **Week 5 Section 3.3–3.4**：平衡似然拟合优度与参数复杂度，选出最优模型 **`LG+G4+I+F`**（`AIC = 29,548.62`，较次优模型低 `98.32`，较等速率 `LG` 低 `1,400.70`） |
| **Step 7.4 最大似然建树与 Bootstrap 支持度** | `02_estimate_trees_bootstrap_and_plot_r.R`<br>`phangorn` + `treesurgeon` | `set.seed(2026)`；主树（`TrimAl -automated1`，`1,169 aa`）：`bootstrap.pml(best_fit, bs = 500, multicore = TRUE, mc.cores = 16, optNni = TRUE)`；未修剪（`1,563 aa`）与零空位核心（`1,038 aa`）各运行 `bs = 200`；调用 `treesurgeon::clade_support()` 与 `phangorn::plotBS()` 双重映射节点支持度 | **Week 5 Section 3.4**：评估全树 23 个非平凡内部分支的统计稳健性（高于课件演示的 `bs = 100`，采用 `bs = 500` 获得更稳定支持度估计） |
| **Step 7.5 外群替换与 NJ/ML 拓扑对比** | `02_estimate_trees_bootstrap_and_plot_r.R`<br>`phytools 2.5-2` + `phangorn` | 用 `phytools::cophylo()` 对比有根 NJ 树与有根 ML 树；将外群替换为 `WP_003114335.1`（*P. aeruginosa*）和 `WP_347048032.1`（*B. fragilis*）重跑 `ClustalO + LG+G4+I+F` 计算 `RF.dist` 与单系性 | **Week 5 Section 3.3 & Week 3 Recap Slide 2**：确证定根位置和 5 个序列组分支对建树算法、比对修剪与外群选择均稳健 |
| **Step 7.6 第三张必需图绘制与分类/不确定性合成** | `02_...R` + `03_synthesize_taxonomic_judgements.py` | 导出第三张必需图 `fig3_rooted_phylogenetic_tree.{png,svg,pdf}`（`300 dpi`、斜体拉丁学名、与 DAY 2 图 2 一致的 `Dark2` 五簇配色、`0.10` 替换/位点比例尺、Bootstrap 图例与店铺标签）；合并成对氨基酸差异、支长与支持度输出各组分类判断与 7 维不确定性矩阵 | **Pipeline Analysis Brief Step 7 & Deliverables**、**Rubric Page 8–9**、**Week 3 Recap Slides 6–7** |
| **Step 7.7 自动化全语义与零干扰 QC** | `04_check_day5_qc.sh` | 检查 `DAY5/data/input/*` `0444` 只读锁、`DAY1–DAY4` `git status` 零改动、课件合规 API、10 对 CSV/TSV 一致性、比对无损性、8 份树文件无负枝且单系性 `TRUE`、图件完整性 | 确保满足验收标准 1 & 2 及一键可复现要求 |

---

## 三、一键复现命令序列

在 `DAY5/` 工作目录下依次执行：

```bash
./venv/bin/python scripts/01_protein_msa_and_quality_qc.py
Rscript scripts/02_estimate_trees_bootstrap_and_plot_r.R
./venv/bin/python scripts/03_synthesize_taxonomic_judgements.py
bash scripts/04_check_day5_qc.sh
```
