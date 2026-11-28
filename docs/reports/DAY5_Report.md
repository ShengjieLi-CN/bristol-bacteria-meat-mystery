# BIOLM0052 Pipeline Analysis Brief — DAY 5 工作报告：26 条 RpoB 蛋白多序列比对、修剪评估、外群定根系统发育树、Bootstrap 支持度与各组分类/不确定性综合判定

* **课程名称**：BIOLM0052 Introduction to Bioinformatics (2026)
* **项目课题**：Bristol Bacteria Meat Mystery（布里斯托尔肉制品细菌性食物中毒溯源调查）
* **工作区路径**：`DAY5/`（位于 `DAY5`）
* **本地执行环境（100% 对齐课件规范）**：
  * **多序列比对与修剪 CLI**：**`Clustal Omega 1.2.4`**（`DAY5/bin/clustalo`，Week 3 Slide 12 & Week 8 Ex 8.5–8.6）、**`TrimAl v1.5.rev1`**（`DAY5/bin/trimal`，Week 3 Slide 22）
  * **Python `3.12.3`**（`DAY5/venv`：`biopython 1.83`、`pandas 3.1.1`、`scipy 1.18.1`、`numpy 2.5.5`、`matplotlib 3.11.2`，详见 [python_session_info.txt](DAY5/results/python_session_info.txt)）
  * **R `4.3.3 (2024-02-29)`**（`DAY5/r_lib`：**`ape 5.8-1`**、**`phangorn 2.12.1`**、**`phytools 2.5-2`**、**`treesurgeon 0.1.0`**、**`ggplot2 4.0.4`**、**`gridExtra 2.3.1`**，详见 [r_session_info.txt](DAY5/results/r_session_info.txt)）
* **核心参考课件**：**Week 3**（`IntroMSAProteinFunctionPrediction_BB.pptx` Slides 4–34、`PracticalWeek3.docx`、`Slides_recap_practical_Week3.pptx`、`tree_thinking_tests.pdf`）、**Week 5**（`R_Phylogenetics_worksheet.html` Exercise 3.1–3.4、`Phylogenetics_R.pptx` Slides 8–14）、**Week 8**（`Python2_worksheet.html` Exercises 6, 8.1, 8.4–8.6）及 **ESS**（`Worked_examples_作业适用性分析.txt`）
* **完成日期**：2026-11-28

---

## 一、DAY 5 完成标准与验收核查清单（Checklist）

| 序号 | 任务指标 / 验收标准 | 完成状态 | 核心产出文件与核验结果 |
| :-: | :--- | :-: | :--- |
| 1 | **完成 26 条蛋白（5 代表 + 20 参考 + 1 外群）多序列比对并系统检查比对质量（Week 3）** | 已完成 | `Clustal Omega 1.2.4` 生成 `1,563` 列同源比对 [rpob_26_untrimmed_clustalo.fasta](DAY5/results/alignments/rpob_26_untrimmed_clustalo.fasta)（及 `.aln`）；逐列量化保守度、香农熵、功能域覆盖与谱系插入缺失，并用 `TrimAl v1.5.rev1` 对比 4 种修剪方案（`-automated1` 与 `-gappyout` 均精确保留 **`1,169` 列**，总空位率由 `24.05%` 降至 **`3.24%`**，保留 `90.14%` 简约信息位点）；详见 [msa_trimming_comparison.csv](DAY5/results/msa_trimming_comparison.csv) 与图 S1 |
| 2 | **基于 AIC 优选演化模型，估计距离法（NJ）与最大似然（ML）树并用外群定根（Week 5 Ex 3.1–3.4）** | 已完成 | 在 `phangorn` 中对比 12 种经验氨基酸替代模型，**`LG+G4+I+F`** 取得全局最低 `AIC = 29,548.62`（较 `WAG+G4+I+F` 低 `98.32`，较无 `+F` 的 `LG+G4+I` 低 `105.61`，较均匀速率 `LG` 低 `1,400.70`）；使用课件包 `treesurgeon::root_node()` 在外群 `WP_195184466.1`（*E. coli* K-12）根枝中点定根，并用 `phytools::cophylo()` 对比有根 NJ 与 ML 树（见 [aa_substitution_model_selection_aic.csv](DAY5/results/aa_substitution_model_selection_aic.csv) 与图 S2） |
| 3 | **全面评估分支 Bootstrap 支持度及修剪/建树方法/外群敏感性** | 已完成 | 固定随机种子 `RNGkind("L'Ecuyer-CMRG"); set.seed(2026)`：主树运行 **`B = 500` 次 ML+NNI Bootstrap**，同时对未修剪（`1,563 aa`）与严格零空位核心（`1,038 aa`）各运行 `B = 200` 次 ML Bootstrap，对 `Blosum62`/`LG` NJ 树各运行 `B = 1,000` 次 Bootstrap，并检验替换外群（*P. aeruginosa*、*B. fragilis*）；全部 5 个科级序列组单系性在所有方案下均达 **`100.0%`**（见 [clade_bootstrap_support_summary.csv](DAY5/results/clade_bootstrap_support_summary.csv)） |
| 4 | **完成第三张必需图（有清晰标签的有根系统发育树）及规范图注** | 已完成 | 输出高分辨率出版级有根 ML 系统发育树 [fig3_rooted_phylogenetic_tree.png](DAY5/results/figures/fig3_rooted_phylogenetic_tree.png)（及 `.svg`、`.pdf`），延续 `DAY2` 图 2 的 `Dark2` 五簇配色，清晰标注斜体拉丁学名、RefSeq 登录号、BLASTP 一致性、5 条代表序列的店铺检出分布、Bootstrap 支持度与 `0.10` 氨基酸替换/位点比例尺 |
| 5 | **系统整理各序列组分类判断、涉事店铺关联及多维度科学不确定性** | 已完成 | 按 **Week 3 Recap Slide 7** 明确区分“100% 支持的最低可靠分类阶元（属 / 种复合群）”与“最近物种匹配”，整理五组综合判定表 [group_taxonomic_judgements_and_uncertainties.csv](DAY5/results/group_taxonomic_judgements_and_uncertainties.csv) 与 7 维不确定性矩阵 [uncertainty_matrix_across_pipeline.csv](DAY5/results/uncertainty_matrix_across_pipeline.csv) |
| 6 | **边做边记录手动步骤与参数、通过验收标准 1 & 2 及负例 QC，并更新总进度** | 已完成 | 手动步骤与参数实时保存在 [Manual_Steps_and_Parameters_Log.md](DAY5/Manual_Steps_and_Parameters_Log.md)；`DAY1–DAY4` 零改动；`04_check_day5_qc.sh` 全部 6 大模块 `PASS`（`0 failures`）并通过负例故障注入测试；总进度已同步更新至上级 `作业框架与当前进度.md` |

---

## 二、26 条 RpoB 蛋白多序列比对质量检查与 `TrimAl` 修剪评估（Step 6）

### 2.1 比对结构特征：保守催化核心 vs 谱系特异插入缺失（参考 Week 3 Slides 12–23 & Practical 第 28–30 行）

对 26 条全长细菌 RpoB 蛋白（`1,161–1,342 aa`）运行 `Clustal Omega 1.2.4` 后得到 **`1,563` 列**比对矩阵（见 [msa_region_quality_summary.csv](DAY5/results/msa_region_quality_summary.csv) 与图 S1）：
1. **高保守同源催化核心区**：
   * 位于 C 端半区的 **`pfam00562`（`RNA_pol_Rpb2_6`）活性裂口结构域**（比对列 `864–1,420`，扣除插入后共 `396` 列）平均空位率仅 **`1.80%`**，占据加权保守度高达 **`0.8200`**，包含 `149` 列 26 序列全一致位点和 `200` 列简约信息位点；其中跨五簇与大肠杆菌外群完全保守的 **30 aa 催化基序 `TQQPLGGKAQFGGQRFGEMEVWALEAYGAA`**（列 `1,411–1,440`）零空位精确对齐。
   * 其余 `PRK00405` 原核 RpoB 核心区（`753` 列）平均空位率仅 **`7.24%`**，包含 `244` 列全一致位点与 `431` 列简约信息位点，提供丰富的跨属与跨门演化信号。
2. **比对困难区与谱系特异结构域插入（Indels）**：
   * **$\gamma$-变形菌纲外群特异插入（共 `250` 列）**：外群 *Escherichia coli* K-12（`1,342 aa`）在列 `1,090–1,185`（`96` 列核心 **SI3 / $\beta\text{i}9$ 结构域插入**）及另两处局部环区（`154` 列）携带仅外群独有的插入序列，内群 25 条革兰氏阳性菌在此 `250` 列上 `100%` 为空位（不含任何内群简约信息位点）。
   * **门级特异表面环与末端悬垂区**：`Bacillota` 门（`Cluster 4–5`，`1,183–1,206 aa`）相较 `Actinomycetota` 门（`Cluster 1–3`，`1,161–1,188 aa`）在列 `440–550` 附近携带一段保守门内插入环；此外 N 端首部与 C 端富含酸性残基尾部（共 `164` 列）平均空位率为 `45.05%`，同源位置对齐不确定性较高。

### 2.2 四种比对修剪策略定量对比表

> 对应数据文件：[msa_trimming_comparison.csv](DAY5/results/msa_trimming_comparison.csv) 及 `.tsv`

| 修剪方案 (`regime_id`) | 调用工具与参数 | 保留列数 (占比) | 移除列数 | 总体空位率 (内群空位率) | 26 序列全一致列 (占比) | 26 序列可变列 | 26 序列简约信息列 (占比) | 方法学定位 |
| :--- | :--- | :-: | :-: | :-: | :-: | :-: | :-: | :--- |
| **`Untrimmed_Full`** | `Clustal Omega 1.2.4` 原始输出 | 1,563 (100.0%) | 0 | 24.05% (24.45%) | 393 (25.14%) | 876 | 740 (47.34%) | 未修剪全长敏感性对照 |
| **`TrimAl_Automated1` (主比对)** | **`trimal -automated1`** | **1,169 (74.79%)** | **394** | **3.24% (3.06%)** | **393 (33.62%)** | **765** | **667 (57.06%)** | **主建树比对（启发式 ML 最优信噪比）** |
| **`TrimAl_Gappyout`** | `trimal -gappyout` | 1,169 (74.79%) | 394 | 3.24% (3.06%) | 393 (33.62%) | 765 | 667 (57.06%) | 空位分布修剪对照（与 `-automated1` 100% 重合） |
| **`Strict_Core_NoGaps`** | `trimal -nogaps` | 1,038 (66.41%) | 525 | 0.00% (0.00%) | 393 (37.86%) | 645 | 555 (53.47%) | 严格完全删除（零空位）保守下界对照 |

**修剪评估结论**：`TrimAl -automated1` 与 `-gappyout` 独立收敛至完全相同的 **`1,169` 列**同源矩阵——100% 剔除了 `250` 列外群特异插入与 `144` 列高空位环/末端不确定列，将总体空位率压缩 **7.4 倍**（`24.05%` → `3.24%`），同时完整保留了 `100%` 的全保守催化骨架（含 `30/30` 活性中心基序）和 **`90.14%`（`667/740`）的简约信息位点**。因此选定 **`TrimAl_Automated1`（`1,169 aa`）** 作为主系统发育推断输入，并将 `Untrimmed_Full` 与 `Strict_Core_NoGaps` 同时纳入建树敏感性验证。

![Supplementary Figure S1: RpoB Multiple Sequence Alignment Quality Inspection and TrimAl Trimming Diagnostics](DAY5/results/figures/figS1_msa_quality_and_trimal_diagnostics.png)

---

## 三、演化模型 AIC 优选、建树方法对比、外群定根与 Bootstrap 支持度评估（Step 7）

### 3.1 基于 AIC 的氨基酸替代模型选择（参考 Week 5 Section 3.3–3.4）

在 `phangorn` 中对主比对（`1,169 aa`）系统拟合 12 种经验氨基酸演化模型（完整表见 [aa_substitution_model_selection_aic.csv](DAY5/results/aa_substitution_model_selection_aic.csv)）：

| 排名 | 模型名称 (`model_id`) | 速率异质性与氨基酸频率设定 | 对数似然 (`logLik`) | 参数数 (`df`) | **`AIC`** | $\Delta\text{AIC}$ | Gamma $\alpha$ / 不变位点 $p_{\text{inv}}$ | 与最优 ML 树 `RF` 距离 |
| :-: | :--- | :--- | :-: | :-: | :-: | :-: | :-: | :-: |
| **1 (选定)** | **`LG+G4+I+F`** | **4 类离散 Gamma + 不变位点 + 经验频率** | **-14,704.308** | **70** | **29,548.616** | **0.000** | **`0.6637` / `0.0928`** | **0 (基准)** |
| 2 | `WAG+G4+I+F` | `+G(4)+I +F` | -14,753.467 | 70 | 29,646.935 | +98.319 | `0.8051` / `0.1233` | 0 |
| 3 | `LG+G4+I` | `+G(4)+I`（矩阵默认平衡频率） | -14,776.115 | 51 | 29,654.229 | +105.613 | `0.6659` / `0.0941` | 0 |
| 4 | `LG+G4` | `+G(4)`（无不变位点，默认频率） | -14,777.855 | 50 | 29,655.710 | +107.094 | `0.5335` / `0.0000` | 0 |
| 5 | `WAG+G4+I` | `+G(4)+I` | -14,830.620 | 51 | 29,763.240 | +214.624 | `0.8467` / `0.1297` | 0 |
| 6 | `JTT+G4+I` | `+G(4)+I` | -14,898.035 | 51 | 29,898.071 | +349.455 | `0.7597` / `0.1264` | 0 |
| 7 | `Blosum62+G4+I` | `+G(4)+I` | -14,984.214 | 51 | 30,070.428 | +521.812 | `0.7957` / `0.1005` | 0 |
| 8–12 | `WAG` / `LG` / `Blosum62` / `JTT` / `Dayhoff` | 位点等速率（Uniform） | -15,391.9 至 -15,614.5 | 49 | 30,881.9–31,326.9 | +1,333.2 至 +1,778.3 | `NA` / `0.0000` | **全部为 0** |

**分子演化解释（跨 DAY 3–DAY 5 证据闭环）**：
1. **位点间速率异质性（`+G4+I`）贡献最大拟合提升（$\Delta\text{AIC} > 1,290$）**：估计的离散 Gamma 形状参数 $\alpha = 0.6637 < 1$ 与不变位点比例 $p_{\text{inv}} = 0.0928$ 定量反映了 RpoB 活性中心裂口强纯化选择（大量零替换位点）与表面可变区快速演化并存的结构特征。
2. **经验氨基酸频率（`+F`）在惩罚 19 个额外自由度后仍显著降低 AIC 达 `105.61` 单位**：直接对应我们在 **DAY 3** 揭示的跨门极端基因组 GC 含量梯度（*Staphylococcus* `38.94%` vs *Micrococcus* `66.89%`）所驱动的氨基酸组成偏倚。
3. **极强的模型稳健性**：全部 12 种氨基酸替代模型的最大似然树具有 **100% 相同的分支拓扑（Robinson–Foulds 距离 `RF = 0`）**。

### 3.2 六种建树与修剪方案及三种外群方案的全局稳健性

> 对应数据文件：[phylogenetic_methods_and_trimming_comparison.csv](DAY5/results/phylogenetic_methods_and_trimming_comparison.csv)、[outgroup_rooting_sensitivity.csv](DAY5/results/outgroup_rooting_sensitivity.csv) 与 [clade_bootstrap_support_summary.csv](DAY5/results/clade_bootstrap_support_summary.csv)

1. **修剪与建树方法一致性**：
   * 主树 `ML_Primary_Automated1`（`1,169 aa`, `LG+G4+I+F`, `B = 500`）与未修剪全长树 `ML_Untrimmed_Full`（`1,563 aa`, `B = 200`）以及 Python `Bio.Phylo` `BLOSUM62` NJ 树在全部 26 个叶节点上的拓扑 **100% 一致（`RF = 0`）**！
   * R 环境下的 `Blosum62` NJ 树（`B = 1,000`）与 `LG` NJ 树（`B = 1,000`）与主 ML 树的无根 `RF` 距离仅为 **`2`**（23 个非平凡内部分支中有 **22 个完全相同**，唯一局部差异位于 `Cluster 3` 内部支持度较低 [`64.6%`] 的参考种对 *Gardnerella vaginalis* + *Bifidobacterium adolescentis*，完全不影响全部 5 条未知代表序列的归属，见图 S2A `phytools::cophylo` 对比）。
2. **外群定根稳健性**：
   * 使用主外群 `WP_195184466.1`（*E. coli* K-12，`Pseudomonadota`）通过 `treesurgeon::root_node()` 定根后，25 条内群序列（`Terrabacteria` / `Kingdom Bacillati`）严格单系，并在根下首分叉处精准劈分为 **`Actinomycetota` 门（`Cluster 1–3`，15 条，`100.0%` ML / `100.0%` NJ Bootstrap）** 与 **`Bacillota` 门（`Cluster 4–5`，10 条，`100.0%` ML / `100.0%` NJ Bootstrap）** 两大姐妹演化支。
   * 将外群替换为同纲 *Pseudomonas aeruginosa*（`WP_003114335.1`）后，25 条内群的有根拓扑与主树 **100% 完全一致（有根 `RF = 0`）**；替换为另一革兰氏阴性门 `Bacteroidota` 的 *Bacteroides fragilis*（`WP_347048032.1`）后，内群、`Actinomycetota`、`Bacillota` 及全部 5 个科级序列组单系性同样 **100% 保持 `TRUE`**。

---

## 四、第三张必需图（有根系统发育树）与规范学术图注（Required Figure 3）

> 图件路径（支持直接用于 DAY 6 最终课程报告）：[fig3_rooted_phylogenetic_tree.png](DAY5/results/figures/fig3_rooted_phylogenetic_tree.png)、[fig3_rooted_phylogenetic_tree.svg](DAY5/results/figures/fig3_rooted_phylogenetic_tree.svg)、[fig3_rooted_phylogenetic_tree.pdf](DAY5/results/figures/fig3_rooted_phylogenetic_tree.pdf)

![Figure 3: Outgroup-Rooted Maximum-Likelihood Phylogenetic Tree of 26 Bacterial RpoB Proteins](DAY5/results/figures/fig3_rooted_phylogenetic_tree.png)

> **Figure 3 Caption (Ready for Final Report / 英文报告标准图注草案):**  
> **Figure 3. Outgroup-rooted maximum-likelihood phylogeny of predicted representative bacterial RpoB proteins (`Cluster 1`–`Cluster 5`), curated NCBI RefSeq reference sequences ($n = 20$), and the *Escherichia coli* K-12 outgroup.** The tree was inferred in R (`phangorn 2.12.1`) from the `TrimAl -automated1` trimmed `Clustal Omega` protein alignment (`1,169` amino acid columns) under the best-fitting substitution model selected by AIC (`LG+G4+I+F`; $\log L = -14,704.31$, $\text{AIC} = 29,548.62$) with nearest-neighbour interchange (`NNI`) rearrangement, and rooted on *Escherichia coli* (`WP_195184466.1`, `Pseudomonadota`) using `treesurgeon::root_node()`. Coloured diamonds (`★`) denote the five full-length cluster medoid representatives translated from the 100 meat-isolate DNA sequences, annotated with their outlet prevalence from Day 2; circles denote species-resolved RefSeq references annotated with accession numbers and pairwise BLASTP amino acid identities. Numbers and colour-coded circles at internal nodes indicate non-parametric bootstrap support percentages from $B = 500$ ML replicates. Right-hand brackets group the five monophyletic bacterial family clades (100% bootstrap support each) and their parent phyla (`Actinomycetota` and `Bacillota`, 100% bootstrap support each), using the same `Dark2` cluster palette as Figure 2. Notably, `Cluster 5` (`seq068_outlet_01`), restricted exclusively to `outlet_01` ($9/15$) and `outlet_02` ($8/15$), nests within the pathogenic *Staphylococcus aureus* species complex (`99.6%` bootstrap). Scale bar: `0.10` amino acid substitutions per site.

![Supplementary Figure S2: Neighbour-Joining vs Maximum-Likelihood Cophylogeny and Subclade Phylograms](DAY5/results/figures/figS2_nj_vs_ml_cophylo_and_subclades.png)

![Supplementary Figure S3: Amino Acid Model Selection via AIC and Multi-Workflow Bootstrap Support Heatmap](DAY5/results/figures/figS3_model_aic_and_bootstrap_robustness.png)

---

## 五、五个推断序列组的分类判断、涉事店铺关联与不确定性综合整理（核心交付成果）

### 5.1 各序列组分类归属、支持度与流行病学定位总表

遵循 **Week 3 Recap Slide 7**（明确指出基于该树能够可靠分类到的最低分类阶元，并警惕单基因树的解释边界），结合成对氨基酸差异表 [representative_to_reference_aa_differences.csv](DAY5/results/representative_to_reference_aa_differences.csv) 与节点支持度表 [clade_bootstrap_support_summary.csv](DAY5/results/clade_bootstrap_support_summary.csv)，将 5 个序列组的分类判断与不确定性汇总如下（完整机器可读表见 [group_taxonomic_judgements_and_uncertainties.csv](DAY5/results/group_taxonomic_judgements_and_uncertainties.csv)）：

| 序列组 (总样本 / 全长一致数) | 检出店铺分布 (DAY 2 列联证据) | 代表序列 ID 与 RpoB 长度 | 科支 / 属支 Bootstrap (`ML_500` \| `NJ_1000`) | 种复合群 / 最近姐妹对 Bootstrap (`ML` \| `NJ`) | 与最近及次近参考种的氨基酸差异数 (`Ident%`) | **可靠最低分类判断 (`Confident Rank`)** 与候选种匹配 | 食品微生物学角色与组别特异不确定性 |
| :-: | :--- | :--- | :-: | :-: | :--- | :--- | :--- |
| **`Cluster 1`**<br>($n = 22$ / 15 全长) | **8 / 8 家店铺广泛存在**<br>(`outlet_01–08` 各 1–5 条，`6.7%–33.3%`) | `seq074_outlet_05`<br>(`1,162 aa`, GC `64.63%`) | `Dermabacteraceae`: **`100%` \| `100%`**<br>*Brachybacterium*: **`100%` \| `100%`** | 3 叶复合支: `93.4%` \| `78.5%`<br>焦点姐妹对: **`100%` \| `100%`** | *B. alimentarium*: **`1/1,162` (`99.91%`)**<br>*B. tyrofermentans*: `56/1,162` (`95.18%`) | **可靠至属级及 *B. alimentarium* 近缘种支**<br>（`Brachybacterium`，cf. *B. alimentarium*） | 常见乳酪/发酵熟食表面共生放线菌，遍布全部 8 店，排除暴发特异病原；因 NCBI 存在 `100%` 一致的 `MULTISPECIES: Brachybacterium` 记录，存在未取样极近缘同属种共享序列的可能 |
| **`Cluster 2`**<br>($n = 22$ / 15 全长) | **7 / 8 家店铺广泛存在**<br>（除 `outlet_07` 外各 1–6 条，`6.7%–50.0%`） | `seq033_outlet_05`<br>(`1,168 aa`, GC `66.89%`) | `Micrococcaceae`: **`100%` \| `100%`**<br>*Micrococcus*: **`100%` \| `100%`** | 3 叶复合支: `95.4%` \| `95.9%`<br>焦点姐妹对: **`100%` \| `100%`** | *M. luteus*: **`0/1,168` (`100.00%`)**<br>*M. endophyticus*: `28/1,168` (`97.60%`) | **可靠至属级及 *M. luteus* 种群**<br>（`Micrococcus luteus` group） | 典型人体皮肤、空气与食品操作表面共生菌；虽与 *M. luteus* 零氨基酸差异且显著区别于 *M. endophyticus*（差 28 aa），但 *M. luteus* 复合群极近缘姐妹种（如 *M. aloeverae*）在单一 `rpoB` 上高度保守 |
| **`Cluster 3`**<br>($n = 17$ / 14 全长) | **6 / 8 家店铺存在**<br>(`outlet_02, 04–08` 各 2–4 条，`13.3%–33.3%`) | `seq053_outlet_02`<br>(`1,187 aa`, GC `61.64%`) | `Bifidobacteriaceae`: **`100%` \| `100%`**<br>传统 *Bifidobacterium* 呈并系 | *B. longum/breve* 支: **`100%` \| `100%`**<br>焦点姐妹对: **`99.6%` \| `99.9%`** | *B. longum*: **`0/1,187` (`100.00%`)**<br>*B. breve*: `6/1,187` (`99.49%`) | **可靠至 *Bifidobacterium longum* 种群**<br>（`Bifidobacteriaceae`） | 常见人体肠道/益生双歧杆菌，非产毒素食源性致病菌；存在两层不确定性：① *B. longum* 含多个亚种（*longum*/*infantis*/*suis*）且距 *B. breve* 仅 6 aa；② *Gardnerella vaginalis* 在树上嵌套于 *B. adolescentis* 旁（`64.6%`），反映双歧杆菌科命名史的已知并系性 |
| **`Cluster 4`**<br>($n = 22$ / 19 全长) | **8 / 8 家店铺广泛存在**<br>(`outlet_01–08` 各 1–5 条，`6.7%–41.7%`) | `seq092_outlet_08`<br>(`1,204 aa`, GC `46.06%`) | `Lactobacillaceae`: **`100%` \| `100%`**<br>*Lactiplantibacillus*: **`100%` \| `100%`** | 3 叶复合支: `94.2%` \| `100%`<br>焦点姐妹对: **`99.8%` \| `100%`** | *L. plantarum*: **`1/1,204` (`99.92%`)**<br>*L. pentosus*: `14/1,204` (`98.84%`) | **可靠至 *Lactiplantibacillus plantarum* 种复合群**<br>（cf. *L. plantarum*） | 肉制品腌制与发酵中最常见的有益乳酸菌，遍布全部 8 店；与 *L. plantarum* 仅差 1 个保守替换（`Positives = 100%`），在零枝长折叠口径（`plotBS`）下末端二分支持度为 `72.8%`，且 `MULTISPECIES` 记录涵盖 *L. paraplantarum* 等复合群成员 |
| **`Cluster 5`**<br>($n = 17$ / 14 全长) | **高度特异局限于 2 / 8 家店铺！**<br>**`outlet_01`: 9/15 (`60.0%`)**<br>**`outlet_02`: 8/15 (`53.3%`)**<br>(`outlet_03–08` 合计 **0/70**) | `seq068_outlet_01`<br>(`1,183 aa`, GC `38.94%`) | `Staphylococcaceae`: **`100%` \| `100%`**<br>*Staphylococcus*: **`99.8%` \| `100%`** | ***S. aureus* 复合群支**: **`99.6%` \| `100%`**<br>焦点姐妹对: **`74.8%` \| `46.5%`** | *S. aureus*: **`1/1,183` (`99.92%`)**<br>*S. argenteus*: **`3/1,183` (`99.75%`)**<br>*S. epidermidis*: `34/1,183` (`97.13%`) | **可靠至 *Staphylococcus aureus* 种复合群**<br>（最近匹配 ***S. aureus***，明确排除表皮葡萄球菌） | **首要疑似暴发病原菌群**：系统发育以 `99.6%` ML / `100%` NJ 支持度将其锚定于凝固酶阳性致病性 *S. aureus* 复合群（排除普通皮肤共生菌 *S. epidermidis*），且检出店铺高度集中于 **`outlet_01` 与 `outlet_02`**，契合夜宵熟肉急性葡萄球菌肠毒素中毒特征 |

### 5.2 贯穿全流程的七大科学局限与不确定性评估（对应最终报告 Discussion 核心论点）

> 对应结构化矩阵：[uncertainty_matrix_across_pipeline.csv](DAY5/results/uncertainty_matrix_across_pipeline.csv)

1. **单基因树（Gene Tree）不必然等同于全基因组物种树（Species Tree）（Week 3 Slides 31–32 & Recap Slide 7）**：
   尽管 `rpoB` 是单拷贝必需核心转录基因，较 16S rRNA 具有更高种间分辨率，但单一基因位点在理论上仍可能受到基因内重组、罕见水平基因转移（HGT）、纯化选择速率差异或不完全谱系分选（ILS）的影响，无法替代多基因核心基因组（cgMLST / WGS）系统发育。
2. **细菌种复合群（Species Complex）内部的极浅层分歧边界**：
   这是本研究最具代表性的系统发育细节——在 `Cluster 5` 中，`{seq068_outlet_01 + S. aureus + S. argenteus}` 复合群分支获得 **`99.6%` ML（未修剪 `100.0%`、NJ `100.0%`）** 的近满分支持，将普通皮肤凝固酶阴性葡萄球菌 *S. epidermidis*（相差 34 aa）彻底排除在外；然而在复合群内部，`seq068_outlet_01` 与 *S. aureus*（相差 1 aa）和最近姐妹种 *S. argenteus*（相差 3 aa，同样可携带葡萄球菌肠毒素基因并引发急性食物中毒！）仅靠 1–2 个信息氨基酸位点区分，因而末端姐妹节点支持度回落至 **`74.8%` ML（`NJ = 46.5%–66.2%`）**。因此，最严谨的分类结论应表述为**可靠归属于 *Staphylococcus aureus* 复合群（与 *S. aureus* 最为接近）**，而非断言单凭 `rpoB` 已 100% 排除 *S. argenteus*。同理，`Cluster 4`（*L. plantarum* 复合群）与 `Cluster 3`（*B. longum* 亚种复合群）也遵循同样的种复合群定界原则。
3. **双歧杆菌科（`Bifidobacteriaceae`）传统属名的并系性（`Cluster 3`）**：
   在有根 ML 和 NJ 树上，`Cluster 3` 的科级参考种 *Gardnerella vaginalis* 与 *Bifidobacterium adolescentis* 聚为一支（`64.6%` ML），位于 `{seq053_outlet_02 + B. longum + B. breve}`（`100.0%` ML）旁侧，导致传统命名的 *Bifidobacterium* 属呈并系。这并非建树错误，而是反映了细菌系统分类学已知的命名遗留问题（基因组分类数据库 GTDB 及全基因组系统发育证实 *Gardnerella* 演化上嵌于广义双歧杆菌支内部），且完全不影响 `seq053_outlet_02` 归属于非致病 *B. longum* 群的结论。
4. **单簇单代表抽样与簇内 DNA 变异/末端截短的解释边界**：
   DAY 3 证实全部 77 条全长 DNA 序列在各自簇内翻译出的 RpoB 氨基酸序列 **100% 一致**，因此每簇 1 条全长 Medoid 代表序列在氨基酸水平无损代表了全长样本；但各簇内部仍存在约 `5%` 的 DNA 同义核苷酸多态性及 23 条 5'/3' 截短序列，单代表蛋白树无法直接分辨 `outlet_01` 与 `outlet_02` 内的 `Cluster 5` 分离株究竟属于同一克隆暴发株还是独立污染株（可通过后续核查簇内 DNA SNP 或全基因组测序解决）。
5. **管家基因鉴定与食源性致病毒力因子的证据鸿沟（Virulence Gap）**：
   葡萄球菌急性食物中毒由热稳定**葡萄球菌肠毒素（Staphylococcal Enterotoxins，`sea`–`see`、`seg`–`sei` 等）**引起，这些毒素基因通常位于噬菌体或致病岛等附属移动遗传元件上。`rpoB` 管家基因测序仅能证实 *S. aureus* 复合群细菌的存在，**不能单独证明菌株携带肠毒素基因，亦不能证明肉制品在售卖前已累积达到致病阈值的预形成肠毒素蛋白**。
6. **流行病学关联不等于直接因果证明（Epidemiological Causation & Sampling Limits）**：
   `Cluster 5` 在 `outlet_01`（`9/15 = 60.0%`）和 `outlet_02`（`8/15 = 53.3%`）高比例检出而在其余 6 家店铺 `0/70` 检出（Fisher 精确检验高度富集），强烈指向这两家夜宵店铺（或向两店共同供货的上游肉类供应商/加工环节）是重点嫌疑源头；但由于每店样本量有限（`8–15` 份）、缺乏定量菌落计数（CFU/g）、缺乏患者呕吐物/粪便临床分离株与进食暴露史匹配，尚需 UKHSA 开展肠毒素免疫检测与临床—食品分离株全基因组 SNP 溯源加以最终确证。

---

## 六、下游衔接检查（面向 DAY 6 报告撰写与 DAY 7 最终整合）

1. **三张课程报告必需图已全部齐备且视觉风格高度统一**：
   * **Figure 1**：`DAY2/results/figures/fig1_pcoa_by_outlet.{png,svg}`（按店铺着色的 PCoA 图）
   * **Figure 2**：`DAY2/results/figures/fig2_pcoa_by_cluster.{png,svg}`（按推断序列组着色的 PCoA 图，`Dark2` 配色）
   * **Figure 3**：`DAY5/results/figures/fig3_rooted_phylogenetic_tree.{png,svg,pdf}`（有清晰标签的有根系统发育树，采用完全一致的 `Dark2` 五簇配色体系与字体层级）
2. **所有支持性证据文件齐备且格式规范**：比对文件（`.fasta`、`.aln`、`.phy`）、树文件（`.nwk`、`.nex`）、模型选择表、Bootstrap 支持度表与分类/不确定性汇总表均已通过 `04_check_day5_qc.sh` 自动质控校验。
