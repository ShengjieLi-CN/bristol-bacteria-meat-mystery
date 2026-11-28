# BIOLM0052 Pipeline Analysis Brief — DAY 3 工作报告：代表序列选择、六阅读框 ORF 预测、蛋白质翻译及 Pandas/Matplotlib 综合分析

* **课程名称**：BIOLM0052 Introduction to Bioinformatics (2026)
* **项目课题**：Bristol Bacteria Meat Mystery（布里斯托尔肉制品细菌性食物中毒溯源调查）
* **工作区路径**：`DAY3/`（位于 `DAY3`）
* **执行环境**：
  * **Python `3.12.3`**（`DAY3/venv`：`biopython 1.83`、`pandas 3.1.1`、`matplotlib 3.11.2`、`numpy 2.5.5`）
  * **Clustal Omega `1.2.4`**（本地安装于 `DAY3/bin/clustalo`，配合 `Bio.AlignIO` 与 `DistanceCalculator("blosum62")` 使用，详见 `results/python_session_info.txt`）
  * **GNU Bash**（自动化质控与合规核验）
* **参考核心课件**：**Week 7** (`Python_Week7_worksheet.html` Section 5.4–5.6, `L6_intro to Python.pptx`)、**Week 8** (`Python2_worksheet.html` Exercises 6, 7.1/7.3, 8.1–8.6, `Python_Bioinf_reduced.pptx`)、**Week 3** (`IntroMSAProteinFunctionPrediction_BB.pptx`)、**Week 5** (`R_Phylogenetics_worksheet.html` Exercise 1.3–1.5 & 3.0) 及 **Week 9** (`L1_github.pptx`, `GitHub_worksheet.html`)
* **完成日期**：2026-11-27（同步新版 `DAY2` 标准流程输入与全课件合规工具链重跑版）

---

## 一、DAY 3 完成标准与课件合规核查清单（Checklist）

| 序号 | 任务指标 / 完成标准 | 完成状态 | 产出文件与验证结果 |
| :-: | :--- | :-: | :--- |
| 1a | **创建独立可复现的 `DAY3` 工作区并同步新版 `DAY2` 标准流程产物** | 已完成 | `DAY3/data/input/` 归档来自 `DAY1` 与新版 `DAY2`（`Clustal Omega 1.2.4` 3,897 列 DNA 比对 + R `ape::dist.dna` JC69/Raw 距离矩阵 + PCoA/k-means/Silhouette）的 7 份输入文件；入口脚本 `01_select_representatives.py` 自动恢复 `0444` 只读位，支持干净 `git clone` 零手动改权限直接通过全流程与 QC |
| 1b | **关联并推送到 GitHub 远程仓库 (`git remote` / `git push`)** | 待配置远程 URL 后推送 | 当前本地环境 `git remote -v` 为空；已在 `DAY3/README.md` 提供完整的远端绑定与推送命令 |
| 2 | **严格遵循 Week 3/7/8 课件工具链（零超纲比对 API）** | 已完成 | 移除全部超纲 `PairwiseAligner` / `substitution_matrices` 调用，统一使用课件教授的 **`Bio.SeqIO`**、**`Bio.AlignIO`**、**`Bio.SeqUtils.ProtParam.ProteinAnalysis`**、**`Bio.Phylo.TreeConstruction.DistanceCalculator("blosum62")`**、**`Clustal Omega 1.2.4`**、**`pandas`** 及 **`matplotlib`** |
| 3 | **边做边记录手动步骤与参数（Markdown 格式保存）** | 已完成 | 实时操作、环境配置与参数决策记录保存在 `DAY3/Manual_Steps_and_Parameters_Log.md`、`DAY3/README.md` 第五节及本报告第二节 |
| 4 | **每组选择一条有明确理由的代表序列，输出“代表序列表”** | 已完成 | `scripts/01_select_representatives.py` 基于新版 `ape::dist.dna` JC69 矩阵选出 5 条代表序列（与重跑前完全一致：`seq074_outlet_05`, `seq033_outlet_05`, `seq053_outlet_02`, `seq092_outlet_08`, `seq068_outlet_01`），导出 **`results/representative_sequences_table.csv`**（及 `.tsv`）与 100 条全样本评估表 `results/all_candidates_ranking_by_cluster.csv` |
| 5 | **参考 Week 7–8 编写 Python 流程预测并选择 ORF，输出“ORF 选择记录”** | 已完成 | `scripts/02_predict_orfs_and_translate.py` 融合 **Week 7 Section 5.6** 自定义密码子字典与 **Week 8 Section 8.3–8.5** Biopython 方法，完成双链六阅读框扫描与 NCBI Table 11 起始密码子评估，导出 **`results/orf_selection_summary.csv`**（及 `.tsv`）与 30 行六框评估表 `results/orf_6frame_candidates_all_reps.csv` |
| 6 | **完成代表序列翻译并输出标准“蛋白 FASTA”** | 已完成 | 导出预测蛋白质序列文件 **`results/representative_proteins.fasta`**（5 条预测蛋白，`1,162–1,204 aa`，无内部终止符 `*`、无简并字符），与 `Bio.Seq.translate(table=11, cds=True)` 100% 逐字符一致，并输出理化指标表 `results/protein_physicochemical_stats.csv` |
| 7 | **结合 Week 8 `pandas` 与 `matplotlib` 完成数据整合、相关性与可视化** | 已完成 | `scripts/03_pandas_matplotlib_analysis.py` 输出分组统计表 `cluster_candidates_pandas_summary.csv`、49 列合并总表 `representative_dna_protein_summary.csv`、描述性相关表 `gc_vs_protein_correlations.csv` 及 3 组科学图表（`results/figures/fig1..fig3` `.png` & `.svg`） |
| 8 | **课件合规 + 全字段语义覆盖版 Fail-Fast 质控与负例检验** | 已完成 | `scripts/04_check_day3_qc.sh` 自动检查脚本合规性并独立重算全部 **30 行六框候选表**、**5 行 ORF 摘要表**及 `Clustal Omega` 蛋白 `BLOSUM62` 距离；正常克隆一键 `PASS`（退出码 `0`），6 项负例故障注入测试全部准确触发 `FAIL`（退出码 `1`） |

---

## 二、手动步骤、脚本架构与关键参数全记录

> 完整实时实验日志另见独立文档：`DAY3/Manual_Steps_and_Parameters_Log.md`

### 2.1 手动操作与新版 `DAY2` 衔接说明（Manual Steps）

1. **同步新版 `DAY2` 标准流程产物**：将新版 `DAY2` 通过 `Clustal Omega 1.2.4` 生成的 3,897 列 DNA 比对（`all_sequences_aligned.fasta`）以及由 R `ape::dist.dna`、`stats::cmdscale`、`stats::kmeans`、`cluster::silhouette` 生成的距离矩阵与聚类表（`pairwise_distances_jc69.csv`、`pairwise_distances_raw.csv`、`pcoa_coordinates_and_clusters.csv`、`cluster_summary_stats.csv`），连同 `DAY1` 的原始合并序列与样本表归档至 `DAY3/data/input/`。
2. **本地部署课件合规环境（`DAY3/venv` + `DAY3/bin/clustalo`）**：通过 `python3 -m venv --system-site-packages DAY3/venv && DAY3/venv/bin/pip install pandas matplotlib` 配置 Python 科学计算环境，并在 `DAY3/bin/clustalo` 部署本地 `Clustal Omega 1.2.4`（均写入 `.gitignore` 避免二进制污染仓库）。
3. **干净克隆只读权限自愈设计**：鉴于 Git 不记录非可执行文件的 `0444` 只读位，`01_select_representatives.py` 启动时调用 `ensure_readonly_inputs()` 自动将 `data/input/*` 锁定为 `0444`，确保新克隆目录按四步顺序运行即可零手动干预通过 `04_check_day3_qc.sh`。

### 2.2 核心参数与课件映射表（Parameter & Courseware Log）

| 分析模块 | 执行脚本与核心函数 | 参数与规则设定 | 课件对应章节与设定依据 |
| :--- | :--- | :--- | :--- |
| **候选代表资格门槛（Tier 1）** | `01_select_representatives.py` -> `evaluate_eligibility()` | `length_bp == modal_length_bp`；`length_bp % 3 == 0`；5′ 首密码子 $\in \{\text{ATG, GTG, TTG}\}$；3′ 末密码子 $\in \{\text{TAA, TAG, TGA}\}$；`internal_stops_frame1 == 0` | **Rubric 高阶认知标准** & **DAY 1 质控结论**：排除 23 条末端截短序列，确保下游 BLASTP 与多序列比对使用的代表序列具备完整的预测编码区边界 |
| **簇内平均距离排序（Tier 2）** | `01_select_representatives.py` -> `mean_within_cluster_jc69` | 主排序键：`min(mean_within_cluster_jc69)`（基于新版 R `ape::dist.dna` JC69 矩阵）；次级破除并列：`nt_diff_to_consensus`、`dist_to_pcoa10_centroid` | **Week 5 Section 1.3–1.5 & Exercise 3 Intro**：在完整成对 JC69 演化距离矩阵上选取平均组内距离最小的代表序列（Medoid） |
| **原核密码子字典与 Table 11 翻译** | `02_predict_orfs_and_translate.py` -> `translate_dna_week7()` | 基于 **Week 7 Section 5.6** 的 `AAs`/`Base1`/`Base2`/`Base3` 构建 64 密码子字典；采用 **NCBI Genetic Code Table 11**（`initiate_as_methionine = True`, `strip_terminal_stop = True`） | **Week 7 Section 5.6** + **Week 8 Section 8.3** + NCBI Table 11 规范：细菌起始位点的 `ATG`/`GTG`/`TTG` 在 CDS 翻译中统一输出起始甲硫氨酸 `M`（与 `Seq.translate(table=11, cds=True)` 一致） |
| **双链六阅读框扫描与起始子集验证** | `02_predict_orfs_and_translate.py` -> `scan_all_six_frames()` | 遍历正反链 6 框（`+1..+3, -1..-3`）；主扫描采用常见细菌起始子集 `{"ATG", "GTG", "TTG"}`，同时记录 Table 11 全部 7 种允许起始子 `{"TTG","CTG","ATT","ATC","ATA","ATG","GTG"}` 的最长 ORF（`longest_table11_all7_orf_aa`） | **Week 8 Section 8.3** 扩展至双链 6 框 + **方法边界验证**：核实是否穷尽 Table 11 全部 7 种允许起始子均不改变五条代表序列的 `+1` 满长选择结论 |
| **Clustal Omega 蛋白比对与距离** | `clustalo` + `Bio.AlignIO.read()` + `DistanceCalculator("blosum62")` | `clustalo --seqtype=Protein --outfmt=fasta --output-order=input-order --threads=1 --force`；比对 5 条全长预测蛋白（`1,304` 列）与 N 端前 50 aa（`68` 列） | **Week 3 Slide 12 & Week 8 Section 8.5**：严格采用课堂讲授的 Clustal Omega 与 `Bio.AlignIO` / `DistanceCalculator` 评估预测蛋白间的同源一致性与 `BLOSUM62` 距离 |
| **Pandas 整合与 Matplotlib 绘图** | `03_pandas_matplotlib_analysis.py` | `pd.read_csv(dtype=...)`、`isna()`/`duplicated()`、`groupby().agg()`、`pd.merge(validate="one_to_one")`、Pearson/Spearman `corr()`；300 DPI PNG + `metadata={"Date": None}` 确定性 SVG | **Week 8 Exercise 6, 7.1/7.3, 8.2, 8.4 & 8.6**：实现课堂要求的 DNA/蛋白 DataFrame 合并、GC 直方图、蛋白长度 vs 分子量散点图及编码片段 GC% 与氨基酸比例的相关性探索 |
| **课件合规与全语义交叉质控** | `04_check_day3_qc.sh` | 检查零超纲比对 API；独立重算 100 条资格与 Medoid、全部 **30 行六框候选表**、**5 行 ORF 摘要表**及 `BLOSUM62` 距离，并核对蛋白 FASTA 头信息与序列 | 确保脚本合规性以及阅读框、坐标、密码子、长度与翻译序列的全字段自洽 |

---

## 三、Step 3：代表序列选择与多维定量论证（基于新版 `DAY2` 输入）

### 3.1 两阶段分层筛选准则（完整性门槛 + 簇内平均演化距离 Medoid）

根据《Pipeline Analysis Brief》Step 3 要求，我们结合序列完整性与新版 `DAY2` 的 `ape::dist.dna` 成对距离矩阵实施两阶段定量筛选：

1. **第一阶段：结构与编码边界完整性门槛（Tier 1 Completeness Gate）—— 排除 23 条末端截短序列**
   * 100 条序列中，77 条达到各簇的主峰全长（`3,489`、`3,507`、`3,564`、`3,615`、`3,552 bp`），其余 **23 条（`3,126–3,471 bp`）存在 5′ 或 3′ 端截短**。
   * 在新版 `DAY2`（Clustal Omega 3,897 列比对 + `ape::dist.dna`）结果中，多条截短序列在组内距离或 PCoA 坐标上非常靠近簇中心，若不先执行完整性过滤极易误选：
     * **`Cluster 1` 的 `seq075_outlet_08`（`3,312 bp`）**：组内平均 JC69 距离低至 `0.05673`（全簇第 2 小），但 5′ 端截短 `177 bp` 且缺失起始密码子（首密码子为 `GCC`）；
     * **`Cluster 2` 的 `seq032_outlet_05`（`3,399 bp`）**：距 PCoA10 质心距离为 `0.02992`（全簇第 2 近，轮廓系数 `0.8120`），组内平均 JC69 距离 `0.05566`（全簇第 3 小），但 5′ 端截短 `108 bp` 且缺失起始密码子（`GAC`）；
     * **`Cluster 3` 的 `seq003_outlet_08`（`3,450 bp`）与 `seq099_outlet_06`（`3,330 bp`）**：`seq003_outlet_08` 轮廓系数达 `0.8510`（距 PCoA10 质心 `0.02918`），但比全长（`3,564 bp`，预测蛋白 `1,187 aa` + 1 个终止密码子）在 3′ 端少 `114 bp`（预测多肽 `1,150 aa`，即**缺失 C 端 37 个氨基酸外加 1 个 3′ 终止密码子**，末端停在 `AAG`）；`seq099_outlet_06` 组内平均 JC69 低至 `0.05533`，但两端共少 `234 bp` 且同时缺失首尾起止密码子；
     * **`Cluster 4` 的 `seq024_outlet_05`（`3,439 bp`）**：比主峰 `3,615 bp` 短 `176 bp`，唯一一条长度非 3 整数倍的序列（阅读框移至 `+2` 且缺失 N 端 59 个氨基酸）。
   * 经 Tier 1 过滤后，5 个序列组分别保留 **15、15、14、19、14 条（共 77 条）** 全长、无内部终止且首尾起始/终止密码子完整的合格候选序列（见图 1A）。

2. **第二阶段：簇内平均成对 JC69 距离最小准则（Tier 2 Evolutionary Medoid）**
   * 参照 **Week 5 Practical Exercise 3 引言**利用成对演化距离筛选代表序列的方法，我们在每个簇的合格全长候选集中选取**簇内平均成对 JC69 距离（`mean_within_cluster_jc69`）最小**的分离株作为代表序列。
   * **跨方法稳健性验证**：在新版 `DAY2`（`Clustal Omega 1.2.4` + `ape::dist.dna`）下选出的 5 条代表序列与重跑前 **100% 完全一致**！核验表明（注：本步骤仅度量样本间成对距离与样本多数派共识接近度，不涉及祖先序列重建或系统发育树分支长度估计）：
     * 这 5 条序列不仅是合格全长集合内的最优解，也同时是各自簇内全部样本（含截短序列）的**全局 JC69 Medoid**，并同时最小化簇内平均未校正 Raw $p$-distance；
     * 在 `Cluster 1, 2, 4, 5` 中，所选代表序列距本簇全长样本多数派核苷酸共识序列（majority-rule consensus）的差异碱基数均为唯一最小，在 `Cluster 3` 中与 `seq046_outlet_07` 并列最小（共识差异率仅 `1.99%–2.22%`，低于新版 Day 2 汇总表中 PCoA10 质心候选序列的 `2.05%–3.04%`）；同时在 `Cluster 3`（`0.8592`）和 `Cluster 5`（`0.8274`）中还恰好取得全簇最高个体轮廓系数。

### 3.2 五个推断序列组的代表序列表（完成标准 1：Representative Sequences Table）

> 对应数据文件：`DAY3/results/representative_sequences_table.csv` 及 `.tsv`；代表序列 DNA FASTA：`DAY3/data/processed/representative_dna_sequences.fasta`

| 序列组 (`Cluster`) | 簇总样本数 (全长合格 / 截短排除) | 检出店铺数 | **选定代表序列 (`representative_id`)** | 来源店铺 (`outlet_id`) | 全长模态长度 (bp) | GC 含量 (%) | 5′..3′ 边界密码子 | 簇内平均 JC69 距离 (排名) | 距样本多数派共识序列差异 (排名) | 新版轮廓系数 $s(i)$ | 次优 Medoid 候选 (`mean_JC69`) | 新版 Day 2 PCoA10 质心候选 (`mean_JC69` / 共识差异) |
| :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: |
| **`Cluster 1`** | 22 (`15` / `7`) | 8 / 8 家 | **`seq074_outlet_05`** | `outlet_05` | **3,489** | 64.63% | `TTG..TGA` | **0.05623** (#1) | **75 bp / 2.15%** (#1) | 0.8157 | `seq004_outlet_03` (0.05809) | `seq065_outlet_02` (0.06233 / 3.04%) |
| **`Cluster 2`** | 22 (`15` / `7`) | 7 / 8 家 | **`seq033_outlet_05`** | `outlet_05` | **3,507** | 66.89% | `GTG..TGA` | **0.05304** (#1) | **75 bp / 2.14%** (#1) | 0.7999 | `seq005_outlet_03` (0.05523) | `seq069_outlet_01` (0.06046 / 2.94%) |
| **`Cluster 3`** | 17 (`14` / `3`) | 6 / 8 家 | **`seq053_outlet_02`** | `outlet_02` | **3,564** | 61.64% | `TTG..TGA` | **0.05484** (#1) | **79 bp / 2.22%** (并列 #1) | **0.8592** (#1) | `seq046_outlet_07` (0.05500) | `seq047_outlet_06` (0.05917 / 2.78%) |
| **`Cluster 4`** | 22 (`19` / `3`) | 8 / 8 家 | **`seq092_outlet_08`** | `outlet_08` | **3,615** | 46.06% | `GTG..TAA` | **0.05346** (#1) | **72 bp / 1.99%** (#1) | 0.8805 | `seq022_outlet_01` (0.05440) | `seq022_outlet_01` (0.05440 / 2.05%) |
| **`Cluster 5`** | 17 (`14` / `3`) | **2 / 8 家** (`01, 02`) | **`seq068_outlet_01`** | `outlet_01` | **3,552** | 38.94% | `TTG..TAA` | **0.06225** (#1) | **77 bp / 2.17%** (#1) | **0.8274** (#1) | `seq077_outlet_02` (0.06337) | `seq077_outlet_02` (0.06337 / 2.36%) |

### 3.3 全队列 100 条序列的翻译一致性与推断边界

全队列核验表（`results/all_100_sequences_orf_verification.csv`）证实：
* **77 条全长候选序列**：在各自所属序列组内，全部全长成员（含次优 Medoid 候选及新版 Day 2 的 PCoA10 质心候选 `seq065_outlet_02`、`seq069_outlet_01`、`seq047_outlet_06`、`seq022_outlet_01`、`seq077_outlet_02`）翻译后均产生**唯一且 100% 逐残基相同的预测蛋白质序列**（组内全长序列间的核苷酸差异全部为同义密码子差异，观测非同义氨基酸差异数为 `0`）。因此，在合格全长候选集合内无论采用 JC69 Medoid 还是 PCoA10 质心指标，进入下游 Step 5–7 的 5 条预测蛋白序列完全不变。
* **23 条末端截短序列（含 `+2` 框的 `seq024_outlet_05`）**：在其**已测序的观测区域（observed region）**内，翻译所得多肽片段均为所属簇全长代表蛋白的精确子串（观测区内非同义差异数为 `0`）；但需严谨指出，**不能仅凭已观测区段一致就推断这些截短样本在未测到的缺失末端区域内也完全没有氨基酸差异**——这也是在 Step 3 必须排除截短序列的重要原因。

---

## 四、Step 4：基于 Week 7–8 的 Python ORF 预测、阅读框选择与翻译流程

### 4.1 课堂代码融合扩展与方法边界说明

我们在 `scripts/02_predict_orfs_and_translate.py` 中基于 **Week 7 Section 5.6** 与 **Week 8 Exercise 8.1–8.5** 构建了完整的六阅读框分析流程：

1. **双链六阅读框扫描（扩展自 Week 7 `CODONS` 字典与 Week 8 Section 8.3 三正向框扫描）**：
   * 使用 `AAs`、`Base1`、`Base2`、`Base3` 构建 64 密码子映射字典及忽略末尾不足 3 碱基余数的 `translate_dna_week7()`，结合反向互补链函数遍历正链（`+1, +2, +3`）与反链（`-1, -2, -3`）全部 6 个阅读框。
2. **细菌遗传密码表（NCBI Table 11）与起始子集合的方法边界**：
   * 64 个密码子在延伸与终止阶段（`TAA`, `TAG`, `TGA`）的映射在 Week 7 字典、NCBI Table 1 与 **NCBI Table 11（Bacterial, Archaeal and Plant Plastid Code）** 之间完全一致。
   * 根据 [NCBI Genetic Code Table 11 说明](https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi#SG11)，Table 11 共定义了 7 种允许的起始密码子（`TTG`, `CTG`, `ATT`, `ATC`, `ATA`, `ATG`, `GTG`），在作为完整 CDS 翻译起始位点时（`cds=True`）均输出 N 端甲硫氨酸 `M`（注：此处指按标准遗传密码规则生成的预测翻译序列，不涉及体内甲酰基去除或首甲硫氨酸切除等翻译后加工成熟过程）。
   * **起始子集核查**：主扫描器采用细菌中最主要的 3 种典型起始密码子子集 `{"ATG", "GTG", "TTG"}` 定位候选 ORF 起点，同时在 `orf_6frame_candidates_all_reps.csv` 的 `longest_table11_all7_orf_aa` 列中记录允许全部 7 种 Table 11 起始子时的最长 ORF。实测表明：5 条代表序列的 `+1` 框在 `ATG/GTG/TTG` 下已达到 **100.0% 全长覆盖（`1..L`）**，即使放宽至全部 7 种 Table 11 起始子，其余 25 个非主框候选最长仅微增至 `388–702 aa`，**完全不改变五条代表序列均选 `+1` 满长框的结论**。

### 4.2 五条代表序列的 ORF 选择记录汇总表（完成标准 2：ORF Selection Record）

> 对应数据文件：`DAY3/results/orf_selection_summary.csv` 及 `.tsv`

| 序列组 | 代表序列 ID | DNA 全长 (bp) | **选定链 / 阅读框** | 编码区坐标 (`1-based`) | 覆盖率 (%) | 起始 / 终止密码子 | 内部终止数 | **预测蛋白长度 (aa)** | 若仅限内部 `ATG` 起始的长度 (少译残基数) | 次优候选框 (`ATG/GTG/TTG` ORF) | 主框相对次优框长度倍数 | 编码区位点 `GC1 / GC2 / GC3` (%) | 预测 MW (Da) / pI / GRAVY | Week 7 函数 vs Biopython `cds=True` |
| :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: |
| **`Cluster 1`** | `seq074_outlet_05` | 3,489 | **`+1` (正链)** | `1..3489` | **100.0%** | **`TTG` / `TGA`** | **0** | **1,162 aa** | 1,073 aa (**少 89 aa**) | `-1` (301 aa) | **3.86×** | `65.8% / 40.0% / 88.2%` | `128,066.85` / `4.75` / `-0.3448` | **100% 一致** |
| **`Cluster 2`** | `seq033_outlet_05` | 3,507 | **`+1` (正链)** | `1..3507` | **100.0%** | **`GTG` / `TGA`** | **0** | **1,168 aa** | 1,076 aa (**少 92 aa**) | `-1` (702 aa) | **1.66×** | `67.2% / 40.7% / 92.9%` | `128,569.33` / `4.77` / `-0.3156` | **100% 一致** |
| **`Cluster 3`** | `seq053_outlet_02` | 3,564 | **`+1` (正链)** | `1..3564` | **100.0%** | **`TTG` / `TGA`** | **0** | **1,187 aa** | 1,089 aa (**少 98 aa**) | `-1` (650 aa) | **1.83×** | `63.6% / 39.1% / 82.3%` | `131,732.31` / `4.87` / `-0.4739` | **100% 一致** |
| **`Cluster 4`** | `seq092_outlet_08` | 3,615 | **`+1` (正链)** | `1..3615` | **100.0%** | **`GTG` / `TAA`** | **0** | **1,204 aa** | 1,154 aa (**少 50 aa**) | `-2` (88 aa) | **13.68×** | `57.7% / 36.0% / 44.6%` | `134,947.76` / `4.97` / `-0.4668` | **100% 一致** |
| **`Cluster 5`** | `seq068_outlet_01` | 3,552 | **`+1` (正链)** | `1..3552` | **100.0%** | **`TTG` / `TAA`** | **0** | **1,183 aa** | 1,136 aa (**少 47 aa**) | `-2` (80 aa) | **14.79×** | `56.5% / 35.7% / 24.8%` | `133,217.88` / `4.91` / `-0.4343` | **100% 一致** |

### 4.3 全量 30 个候选阅读框（5 条代表序列 × 6 个阅读框）对比明细表

> 对应数据文件：`DAY3/results/orf_6frame_candidates_all_reps.csv`

| 序列组与代表序列 | 阅读框 | 框内总终止数 | 最长无终止片段 (aa) | 内部 `ATG` 起始 ORF (aa) | `ATG/GTG/TTG` ORF (aa) | Table 11 全 7 起始子 ORF (aa) | 原序列坐标 (`1-based`) | 起始..终止 | 覆盖率 (%) | 框内 `GC1 / GC2 / GC3` (%) | 选择 / 排除结论与说明 |
| :--- | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :--- |
| **`C1` `seq074_outlet_05`** | **`+1`** | **1** | **1,162** | 1,073 | **1,162** | **1,162** | `1..3489` | `TTG..TGA` | **100.00%** | `65.8 / 40.0 / 88.2` | **选定（100% 覆盖完整细菌 CDS，0 内部终止）** |
| `C1` `seq074_outlet_05` | `-1` | 10 | 401 | 18 | 301 | 388 | `847..1752` | `GTG..TAG` | 25.97% | `90.0 / 39.2 / 63.5` | 排除（远短于 `+1`；与高 `GC3` 反义影子 ORF 特征相符） |
| `C1` `seq074_outlet_05` | `-2` | 22 | 163 | 138 | 154 | 154 | `2145..2609` | `TTG..TAG` | 13.33% | `37.0 / 70.8 / 87.0` | 排除（22 个终止密码子碎裂） |
| `C1` `seq074_outlet_05` | `+2` | 27 | 120 | 77 | 96 | 96 | `2420..2710` | `GTG..TGA` | 8.34% | `38.5 / 91.7 / 68.8` | 排除（27 个终止密码子碎裂） |
| `C1` `seq074_outlet_05` | `+3` | 19 | 173 | 91 | 91 | 130 | `591..866` | `ATG..TAA` | 7.91% | `87.9 / 64.8 / 36.3` | 排除（19 个终止密码子碎裂） |
| `C1` `seq074_outlet_05` | `-3` | 50 | 92 | 43 | 43 | 87 | `1925..2056` | `TTG..TGA` | 3.78% | `58.1 / 93.0 / 44.2` | 排除（50 个终止密码子碎裂） |
| **`C2` `seq033_outlet_05`** | **`+1`** | **1** | **1,168** | 1,076 | **1,168** | **1,168** | `1..3507` | `GTG..TGA` | **100.00%** | `67.2 / 40.7 / 92.9` | **选定（100% 覆盖完整细菌 CDS，0 内部终止）** |
| `C2` `seq033_outlet_05` | `-1` | 2 | 712 | 0 | 702 | 702 | `1369..3477` | `GTG..TAG` | 60.14% | `93.2 / 39.9 / 69.0` | 排除（覆盖 60.1% 短于 `+1`；与高 `GC3` 反义影子候选相符） |
| `C2` `seq033_outlet_05` | `-2` | 18 | 291 | 267 | 280 | 280 | `2178..3020` | `GTG..TAG` | 24.04% | `39.3 / 70.0 / 92.9` | 排除（18 个终止密码子碎裂） |
| `C2` `seq033_outlet_05` | `+3` | 10 | 250 | 0 | 162 | 235 | `162..650` | `GTG..TGA` | 13.94% | `92.6 / 58.6 / 42.0` | 排除（10 个终止密码子碎裂） |
| `C2` `seq033_outlet_05` | `+2` | 35 | 112 | 41 | 64 | 64 | `1382..1576` | `GTG..TGA` | 5.56% | `48.4 / 92.2 / 62.5` | 排除（35 个终止密码子碎裂） |
| `C2` `seq033_outlet_05` | `-3` | 52 | 71 | 0 | 35 | 50 | `683..790` | `GTG..TGA` | 3.08% | `65.7 / 88.6 / 42.9` | 排除（52 个终止密码子碎裂） |
| **`C3` `seq053_outlet_02`** | **`+1`** | **1** | **1,187** | 1,089 | **1,187** | **1,187** | `1..3564` | `TTG..TGA` | **100.00%** | `63.6 / 39.1 / 82.3` | **选定（100% 覆盖完整细菌 CDS，0 内部终止）** |
| `C3` `seq053_outlet_02` | `-1` | 6 | 655 | 506 | 650 | 650 | `268..2220` | `TTG..TGA` | 54.80% | `82.8 / 38.6 / 62.8` | 排除（覆盖 54.8% 短于 `+1`；与高 `GC3` 反义影子候选相符） |
| `C3` `seq053_outlet_02` | `-2` | 29 | 135 | 99 | 111 | 111 | `1314..1649` | `TTG..TGA` | 9.43% | `43.2 / 65.8 / 82.9` | 排除（29 个终止密码子碎裂） |
| `C3` `seq053_outlet_02` | `+3` | 34 | 108 | 75 | 79 | 79 | `2166..2405` | `GTG..TAA` | 6.73% | `88.6 / 68.4 / 34.2` | 排除（34 个终止密码子碎裂） |
| `C3` `seq053_outlet_02` | `+2` | 39 | 78 | 37 | 73 | 73 | `950..1171` | `GTG..TGA` | 6.23% | `32.9 / 78.1 / 72.6` | 排除（39 个终止密码子碎裂） |
| `C3` `seq053_outlet_02` | `-3` | 49 | 100 | 13 | 65 | 91 | `1610..1807` | `GTG..TGA` | 5.56% | `75.4 / 81.5 / 35.4` | 排除（49 个终止密码子碎裂） |
| **`C4` `seq092_outlet_08`** | **`+1`** | **1** | **1,204** | 1,154 | **1,204** | **1,204** | `1..3615` | `GTG..TAA` | **100.00%** | `57.7 / 36.0 / 44.6` | **选定（100% 覆盖完整细菌 CDS，0 内部终止）** |
| `C4` `seq092_outlet_08` | `-2` | 44 | 89 | 50 | 88 | 88 | `3327..3593` | `TTG..TAG` | 7.39% | `29.6 / 64.8 / 38.6` | 排除（44 个终止密码子碎裂，最长 88 aa） |
| `C4` `seq092_outlet_08` | `-1` | 58 | 78 | 66 | 77 | 77 | `3379..3612` | `TTG..TGA` | 6.47% | `41.6 / 24.7 / 64.9` | 排除（58 个终止密码子碎裂，最长 77 aa） |
| `C4` `seq092_outlet_08` | `+2` | 61 | 71 | 51 | 67 | 67 | `1151..1354` | `TTG..TAA` | 5.64% | `37.3 / 49.3 / 58.2` | 排除（61 个终止密码子碎裂，最长 67 aa） |
| `C4` `seq092_outlet_08` | `-3` | 68 | 78 | 64 | 64 | 72 | `1925..2119` | `ATG..TAG` | 5.39% | `68.8 / 37.5 / 45.3` | 排除（68 个终止密码子碎裂，最长 64/72 aa） |
| `C4` `seq092_outlet_08` | `+3` | 141 | 43 | 11 | 21 | 35 | `3240..3305` | `TTG..TGA` | 1.83% | `61.9 / 42.9 / 42.9` | 排除（141 个终止密码子碎裂，最长 21/35 aa） |
| **`C5` `seq068_outlet_01`** | **`+1`** | **1** | **1,183** | 1,136 | **1,183** | **1,183** | `1..3552` | `TTG..TAA` | **100.00%** | `56.5 / 35.7 / 24.8` | **选定（100% 覆盖完整细菌 CDS，0 内部终止）** |
| `C5` `seq068_outlet_01` | `-2` | 41 | 97 | 40 | 80 | 80 | `3255..3497` | `TTG..TAA` | 6.84% | `28.8 / 55.0 / 26.3` | 排除（41 个终止密码子碎裂，最长 80 aa） |
| `C5` `seq068_outlet_01` | `-3` | 64 | 78 | 75 | 77 | 77 | `2939..3172` | `GTG..TAG` | 6.59% | `62.3 / 26.0 / 40.3` | 排除（64 个终止密码子碎裂，最长 77 aa） |
| `C5` `seq068_outlet_01` | `+2` | 88 | 57 | 47 | 52 | 53 | `3131..3289` | `TTG..TAA` | 4.48% | `44.2 / 26.9 / 65.4` | 排除（88 个终止密码子碎裂，最长 52/53 aa） |
| `C5` `seq068_outlet_01` | `-1` | 95 | 60 | 50 | 50 | 54 | `1897..2049` | `ATG..TGA` | 4.31% | `38.0 / 50.0 / 68.0` | 排除（95 个终止密码子碎裂，最长 50/54 aa） |
| `C5` `seq068_outlet_01` | `+3` | 142 | 44 | 15 | 15 | 39 | `1119..1166` | `ATG..TAA` | 1.35% | `33.3 / 26.7 / 46.7` | 排除（142 个终止密码子碎裂，最长 15/39 aa） |

### 4.4 阅读框选择的分子生物学论证与推断边界

1. **为什么选择正链 `+1` 框（`1..L`，覆盖率 `100.0%`）？**
   * 全部 5 条代表序列在 `+1` 框均从第 `1..3` 位起始密码子（`TTG` 或 `GTG`）连续无中断地延伸至最末端的唯一终止密码子（`TGA` 或 `TAA`），完整覆盖 `100.00%` 的测序片段（`1,162–1,204 aa`），且经 `Clustal Omega 1.2.4` 多序列比对（`1,304` 列）后在全长范围内保持 `48.34%–72.80%` 的成对氨基酸序列一致性。
   * 在密码子位点组成上（图 2B），尽管 5 条测序片段的总 GC 含量相差近 28 个百分点（`38.94%–66.89%`），`+1` 框的第二密码子位点 `GC2` 均收窄在 `35.67%–40.67%`，且 5 组一致满足 `GC1`（`56.47%–67.21%`）> `GC2`（`35.67%–40.67%`），而第三位点 `GC3` 在 `24.77%–92.89%` 间大幅变化，符合典型细菌蛋白质编码框的位点组成规律。

2. **对高 GC 组（`Cluster 1–3`）反义链 `-1` 框较长候选区的审慎评估**：
   * `Cluster 1, 2, 3` 的 `-1` 框存在 `301 aa`、`702 aa`、`650 aa` 的无中断候选区。本阶段优先选择 `+1` 框而非 `-1` 框的直接依据是：`+1` 框在全部 5 个簇中均具有 `100.0%` 的全长覆盖率与跨全部 5 簇的同源可比对性，而 `-1` 框仅覆盖 `25.97%–60.14%` 且在 `Cluster 4–5` 中骤降至 `6.47%`（`77 aa`）和 `4.31%`（`50 aa`）。
   * **序列组成层面的候选解释**：由于 `-1` 框三联体与 `+1` 框密码子相位完全反向互补，`-1` 框出现终止密码子 `TAA`/`TAG`/`TGA` 当且仅当 `+1` 框出现 `TTA`/`CTA`/`TCA`。在 `GC3` 高达 `82.31%–92.89%` 的 `Cluster 1–3` 中，`+1` 框仅含 `10, 2, 6` 个 `TTA/CTA/TCA`（而低 `GC3` 的 `Cluster 4–5` 含 `58, 95` 个），因此高 GC 编码链伴随的“反义影子 ORF（antisense shadow ORF）”是解释 `-1` 框出现较长无终止区间的合理候选机制；外部数据库同源性证据将在 **DAY 4（Step 5 BLASTP）** 中正式核实。

3. **为什么采用 5′ 端首密码子 `TTG`/`GTG` 起始而非从内部首个 `ATG` 截断？**
   * 全部 77 条全长序列均以第 `1..3` 位的 `TTG` 或 `GTG` 起始。若强制要求从内部首个同框 `ATG`（分别位于 `C1` 第 90 位、`C2` 第 93 位、`C3` 第 99 位、`C4` 第 51 位、`C5` 第 48 位密码子）开始翻译，将分别少译 **89、92、98、50 和 47 个 N 端氨基酸**（图 2A 黄色刻度线）。
   * 使用 `Clustal Omega 1.2.4` 对各预测蛋白 **N 端前 50 个氨基酸（`p[:50]`）** 进行多序列比对（表 5.2；注：`C1–C4` 的前 50 aa 完全位于各自内部首 `ATG` 上游，而 `C5` 的内部首 `ATG` 位于第 48 位密码子，故其前 50 aa 包含上游全部 47 aa 外加第 48 位 `M` 及之后 2 aa）可见，`C4` 与 `C5` 在 N 端前 50 aa 仍具有 **`64.15%`（34/53）** 的序列一致性，`C1` 与 `C2` 具有 **`49.06%`（26/53）** 的一致性。这种跨簇 N 端序列保守性支持将 `nt 1..3` 起始的完整区间纳入预测编码序列（注：此处仅描述观测到的跨簇序列保守现象，不对具体的分子选择压力机制下定论）。

---

## 五、结合 Week 8 `Clustal Omega` / `pandas` / `matplotlib` 的综合统计与可视化

### 5.1 预测蛋白质一级序列理化指标表（Week 8 Exercise 8.4 `ProtParam`）

> 对应数据文件：预测蛋白 FASTA 为 **`DAY3/results/representative_proteins.fasta`**；合并总表为 `DAY3/results/representative_dna_protein_summary.csv`

| 序列组 | 代表蛋白 ID (`FASTA ID`) | 预测长度 (aa) | 预测分子量 MW (Da) | 理论等电点 (pI) | 亲疏水均值 (GRAVY) | 芳香族比例 | 经验不稳定指数 | GC 富集密码子氨基酸 `G+A+R+P` (%) | AT 富集密码子氨基酸 `F+Y+M+I+N+K` (%) | 酸性残基 `D+E` (%) |
| :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: |
| **`Cluster 1`** | `seq074_outlet_05` | **1,162** | 128,066.85 | 4.75 | -0.3448 | 0.0577 | 38.63 | 27.19% | 21.17% | 17.04% |
| **`Cluster 2`** | `seq033_outlet_05` | **1,168** | 128,569.33 | 4.77 | -0.3156 | 0.0616 | 38.85 | 28.50% | 20.72% | 16.35% |
| **`Cluster 3`** | `seq053_outlet_02` | **1,187** | 131,732.31 | 4.87 | -0.4739 | 0.0657 | 32.69 | 26.61% | 23.42% | 16.35% |
| **`Cluster 4`** | `seq092_outlet_08` | **1,204** | 134,947.76 | 4.97 | -0.4668 | 0.0681 | 37.05 | 24.99% | 25.42% | 16.61% |
| **`Cluster 5`** | `seq068_outlet_01` | **1,183** | 133,217.88 | 4.91 | -0.4343 | 0.0693 | 39.43 | 24.43% | 25.10% | 16.90% |

> **理化指标解读边界**：上表中的理论分子量、等电点、GRAVY 亲疏水均值（负值表示平均组成偏亲水）及 Guruprasad 经验不稳定指数（`32.69–39.43`）均由 `ProtParam` 根据预测一级氨基酸序列直接计算，用于跨簇序列特征对比，不等同于实验测定的热力学稳定性或蛋白质折叠溶解度预测。

### 5.2 五条预测代表蛋白的 `Clustal Omega` 成对一致性与 `BLOSUM62` 距离矩阵（Week 8 Exercise 8.5）

> 对应数据文件：`DAY3/results/representative_protein_pairwise_identity.csv`（由 `Clustal Omega 1.2.4` 多序列比对 `data/processed/representative_proteins_aligned.fasta` [`1,304` 列] 与 `Bio.Phylo.TreeConstruction.DistanceCalculator("blosum62")` 计算；单元格格式为：**全长蛋白一致性%** / `BLOSUM62` 距离 / *(N 端前 50 aa 一致性%)*）

| 代表蛋白 | `C1: seq074_outlet_05` (1,162 aa) | `C2: seq033_outlet_05` (1,168 aa) | `C3: seq053_outlet_02` (1,187 aa) | `C4: seq092_outlet_08` (1,204 aa) | `C5: seq068_outlet_01` (1,183 aa) |
| :-: | :-: | :-: | :-: | :-: | :-: |
| **`C1: seq074_outlet_05`** | **100.00%** / `0.0000` *(100.0%)* | **72.80%** / `0.2570` *(49.06%)* | **64.93%** / `0.3162` *(35.59%)* | **49.45%** / `0.4118` *(18.33%)* | **51.54%** / `0.3949` *(16.67%)* |
| **`C2: seq033_outlet_05`** | — | **100.00%** / `0.0000` *(100.0%)* | **65.27%** / `0.3264` *(32.14%)* | **49.38%** / `0.4107` *(21.31%)* | **52.21%** / `0.3862` *(19.67%)* |
| **`C3: seq053_outlet_02`** | — | — | **100.00%** / `0.0000` *(100.0%)* | **48.34%** / `0.4249` *(19.35%)* | **48.80%** / `0.4256` *(12.31%)* |
| **`C4: seq092_outlet_08`** | — | — | — | **100.00%** / `0.0000` *(100.0%)* | **68.29%** / `0.2735` *(64.15%)* |
| **`C5: seq068_outlet_01`** | — | — | — | — | **100.00%** / `0.0000` *(100.0%)* |

### 5.3 跨簇精确保守序列区块与 Week 8 `pandas` / `matplotlib` 可视化解读

1. **五条预测蛋白共有的精确保守氨基酸区块**：
   * 5 条代表蛋白经 `Clustal Omega` 比对后的全长两两一致性介于 **`48.34%–72.80%`** 之间（图 3B），且严格共享多段 **100% 零差异的连续氨基酸基序**，包括长达 **30 aa** 的连续区块 `TQQPLGGKAQFGGQRFGEMEVWALEAYGAA`（位于各蛋白第 `1036–1089` 位附近，紧邻下游第 31 位存在 `Y/F` 替换：`C1,3,4,5` 为 `Y`，`C2` 为 `F`）、**13 aa** 区块 `GLSRMERVVRERM`、**12 aa** 区块 `KRRLSALGPGGL`，以及 **9 aa** 区块 `SQLSQFMDQ`、`PEGPNIGLI`（构成含单一位点替换的保守区 `GRMCPIE[T/S]PEGPNIGLI`，其中 `C3` 为 `S`，其余四组为 `T`）和 `NMQRQAVPL`。这些高度保守区块表明 5 个序列组编码同一种细菌同源蛋白（具体蛋白名称与分类学归属留待 DAY 4 BLASTP 鉴定）。

2. **`pandas` 与 `matplotlib` 探索性关联分析（Week 8 Exercise 8.2, 8.4 & 8.6，对应 `gc_vs_protein_correlations.csv`）**：
   * **图 1（`results/figures/fig1_candidates_and_gc_distribution.png`）**：左图展示新版 `DAY2` 下 100 条序列的长度与簇内平均 JC69 距离分布（星号标出 5 条全长 Medoid 代表，叉号标出被过滤的 23 条末端截短序列）；右图按 **Week 8 Exercise 8.2** 绘制 100 条序列的 DNA GC 含量堆叠直方图。
   * **图 2（`results/figures/fig2_six_frame_orf_and_codon_gc.png`）**：左图对比 5 条代表序列全部 6 个阅读框的候选 ORF 长度及内部 `ATG` 截断损失；右图展示 `+1` 框 `GC1`、`GC2`、`GC3` 随序列组的变化及 `-1` 框终止密码子计数。
   * **图 3（`results/figures/fig3_protein_properties_and_gc_effect.png`）**：
     * **Panel A（Week 8 Ex 8.4）**：预测蛋白长度（`1,162–1,204 aa`）与分子量（`128.07–134.95 kDa`）呈强线性正相关（$r = 0.954$）；
     * **Panel B**：`5 × 5` `Clustal Omega` 全长蛋白氨基酸一致性热图（再现 `C1–C2–C3` 与 `C4–C5` 两大分支结构）；
     * **Panel C（Week 8 Ex 8.6 Step 9，描述性探索 $n = 5$）**：在这 5 条代表编码序列片段上，片段总 GC% 与第三位点 `GC3` 同步大幅变化（Pearson $r = 0.9992$, Spearman $\rho = 1.00$）；与此同时，预测蛋白的酸性残基比例 `D+E`（`16.35%–17.04%`）和理论等电点 `pI`（`4.75–4.97`）变化幅度较小，而由富 G/C 密码子编码的氨基酸总比例（`G+A+R+P`：`24.43%–28.50%`，$r = +0.9568, \rho = +1.00$）与由富 A/T 密码子编码的氨基酸总比例（`F+Y+M+I+N+K`：`20.72%–25.42%`，$r = -0.9092, \rho = -0.90$）分别与片段 DNA GC% 呈正、负描述性相关（注：鉴于代表序列数 $n = 5$ 且数据仅覆盖单一编码片段，此处仅报告观测到的描述性相关趋势，不作全基因组层面外推、同义/非同义演化分解或因果推断）。

![Figure 1: Candidate Eligibility/Medoid Selection and 100-Isolate GC Content Histogram](results/figures/fig1_candidates_and_gc_distribution.png)

![Figure 2: Six-Frame Candidate ORF Lengths and Frame +1 Codon-Position GC Profile](results/figures/fig2_six_frame_orf_and_codon_gc.png)

![Figure 3: Protein Length vs Molecular Weight, Clustal Omega Pairwise Identity Heatmap, and GC vs Amino Acid Composition](results/figures/fig3_protein_properties_and_gc_effect.png)

---

## 六、升级版课件合规与全语义质控（`04_check_day3_qc.sh`）核验摘要

运行 `bash scripts/04_check_day3_qc.sh`（日志见 `DAY3/results/day3_qc_report.txt`）完成以下全部核验并输出 **`OVERALL DAY 3 QC STATUS: PASS (0 failures)`**：
1. **课件合规核验**：自动扫描 `DAY3/scripts/*.py`，确认零 `PairwiseAligner` / `substitution_matrices` 超纲调用，蛋白比对与距离计算严格通过 `Clustal Omega 1.2.4`、`Bio.AlignIO` 与 `DistanceCalculator("blosum62")` 完成。
2. **干净 Git 克隆零干预复现**：在 `/tmp` 临时克隆目录中删除 `results/` 与 `data/processed/` 后依次运行 `01`、`02`、`03`、`04` 四个脚本，`01` 自动将检出的 `0644` 输入文件锁定为 `0444`，`04` 直接以退出码 `0` 通过，全部重生成的确定性表格、FASTA、比对文件与 PNG/SVG 图表与原文件 100% 逐字节一致。
3. **全字段独立重算与六项负例测试**：独立重算全部 **30 行六阅读框候选表**与 **5 行 ORF 选择摘要表**的所有字段，并在 `/tmp` 副本中通过全部 6 项负例故障注入测试（同时篡改 CSV/TSV `selected_frame=-3`、篡改 30 行表 `longest_bact_orf_aa=99999`、互换 `outlet_id`、单氨基酸突变、CSV 多余逗号、输入文件可写 `0644` 均准确返回退出码 `1`）。
