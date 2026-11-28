# BIOLM0052 Pipeline Analysis Brief — DAY 4 工作报告：在线 BLASTP 蛋白功能与分类鉴定、参考序列选择、外群论证及下游建树兼容性验证

* **课程名称**：BIOLM0052 Introduction to Bioinformatics (2026)
* **项目课题**：Bristol Bacteria Meat Mystery（布里斯托尔肉制品细菌性食物中毒溯源调查）
* **工作区路径**：`DAY4/`（位于 `DAY4`）
* **在线分析工具**：
  * **NCBI Protein BLAST (`blastp`)**：https://blast.ncbi.nlm.nih.gov/Blast.cgi?PAGE=Proteins（检索号 `RID: GN7H9EZ2014`、`GN9742Z0016`、`GN9MUAD5016`、`GN9896B1014`、`GN9NTCJK014`）
  * **NCBI Conserved Domain Search (`CD-Search v3.21`)**：https://www.ncbi.nlm.nih.gov/Structure/cdd/wrpsb.cgi
  * **NCBI Entrez Protein / Taxonomy**：https://www.ncbi.nlm.nih.gov/protein/
* **本地执行环境**：
  * **Python `3.12.3`**（`DAY4/venv`：`biopython 1.83`、`pandas 3.1.1`、`matplotlib 3.11.2`、`scipy 1.18.1`、`numpy 2.5.5`，详见 `results/python_session_info.txt`）
  * **Clustal Omega `1.2.4`**（`DAY4/bin/clustalo`）
  * **R `4.3.3 (2024-02-29)`**（`ape 5.8-1`、`cluster 2.1.6`、`ggplot2 4.0.4`，详见 `results/r_session_info.txt`）
* **参考核心课件**：**Week 3** (`IntroMSAProteinFunctionPrediction_BB.pptx`、`PracticalWeek3.docx`、`Slides_recap_practical_Week3.pptx`、`tree_thinking_tests.pdf`)、**Week 5** (`R_Phylogenetics_worksheet.html` Exercise 3.1–3.2、`Phylogenetics_R.pptx` Slide 8–14)、**Week 8** (`Python2_worksheet.html` Exercises 6, 8.1, 8.3–8.6、`Python_Bioinf_reduced.pptx`) 及 **Week 9** (`L1_github.pptx`)
* **完成日期**：2026-11-28

---

## 一、DAY 4 完成标准与验收核查清单（Checklist）

| 序号 | 任务指标 / 验收标准 | 完成状态 | 产出文件与核验结果 |
| :-: | :--- | :-: | :--- |
| 1 | **使用 NCBI Protein BLAST 在线工具完成 BLASTP 检索并边做边记录手动步骤与参数** | 已完成 | 使用 `https://blast.ncbi.nlm.nih.gov/Blast.cgi?PAGE=Proteins` 完成全库 `nr` 主检索（`RID: GN7H9EZ2014`）及 4 次 `Organism` 定向检索；完整手动操作与默认/实测参数保存在 [Manual_Steps_and_Parameters_Log.md](DAY4/Manual_Steps_and_Parameters_Log.md) |
| 2 | **确认编码蛋白功能与各序列组候选细菌分类群** | 已完成 | 全部 5 条代表预测蛋白均以 **100% 覆盖度、`E = 0.0`、`99.91%–100.00%` 序列一致性**及完整保守结构域（`PRK00405` / `COG0085` / `TIGR02013` / `cd00653` / `pfam00562`，`EC 2.7.7.6`）确认为细菌 **DNA 指导的 RNA 聚合酶 $\beta$ 亚基（RpoB）**；汇总表见 [protein_function_and_conserved_domains.csv](DAY4/results/protein_function_and_conserved_domains.csv) |
| 3 | **每条代表蛋白选择 4 条适当参考序列（共 20 条），保存 accession、分类、覆盖度、相似度、E-value 和选择理由** | 已完成 | 按统一的“焦点最近种—同属近缘种—同属远缘种—同科姐妹属”四层分类广度框架选出 **20 条无重复全长 `WP_` RefSeq 参考序列**（全部 `Query Cover = 100.0%`，`E = 0.0`，同时记录精确氨基酸一致性 `Per. Ident` 与 `BLOSUM62` 保守替换相似度 `% Positives`）；见 [selected_reference_sequences_table.csv](DAY4/results/selected_reference_sequences_table.csv)（及 `.tsv`） |
| 4 | **选择并多维度定量论证外群（Outgroup）** | 已完成 | 跨越 3 个候选门评估 5 条外群同源序列，选定 **`WP_195184466.1` (*Escherichia coli* K-12, `Pseudomonadota` / Gracilicutes, `1,342 aa`)** 作为全数据集唯一主外群；定量评估表见 [outgroup_selection_and_candidates_table.csv](DAY4/results/outgroup_selection_and_candidates_table.csv)（及 `.tsv`） |
| 5 | **下载完整参考序列与外群序列，并确保不影响后续 DAY 5 分析流程（验收标准 1）** | 已完成 | 原始 NCBI FASTA 保存在 `data/raw_blast/` 与 `results/*_ncbi_raw.fasta`；按 **Week 3 Slide 3** 清理空格与方括号后生成 [reference_sequences.fasta](DAY4/results/reference_sequences.fasta)（20 条）、[outgroup_sequence.fasta](DAY4/results/outgroup_sequence.fasta)（1 条）及供 DAY 5 直接使用的 26 条合并序列 [combined_26_proteins_for_day5.fasta](DAY4/results/combined_26_proteins_for_day5.fasta)，经 `Clustal Omega 1.2.4`、Biopython `Bio.Phylo` 与 R `ape` 三重验证 100% 兼容且单系定根全部通过 |
| 6 | **确保使用的方法及 Python/R 工具与课件一致（验收标准 2）并通过负例 QC 测试** | 已完成 | 脚本严格使用课件讲授的 `Bio.SeqIO`、`Bio.AlignIO`、`ProteinAnalysis`、`DistanceCalculator("blosum62")`、`DistanceTreeConstructor`、`Bio.Phylo`、`Clustal Omega`、`pandas`、`matplotlib` 与 R `ape`；`04_check_day4_qc.sh` 正向运行 `PASS`（退出码 `0`），6 项负例故障注入测试全部准确拦截（退出码 `1`） |

---

## 二、手动在线检索策略与关键参数摘要

> 详细分步实时日志见 [Manual_Steps_and_Parameters_Log.md](DAY4/Manual_Steps_and_Parameters_Log.md)；原始归档数据见 `DAY4/data/raw_blast/`。

1. **为什么将在线 BLASTP 数据库从页面默认 `ClusteredNR` 切换为标准 `nr` 并将 `Max target sequences` 设为 `500`？**
   * **Week 3 Practical (`PracticalWeek3.docx`)** 明确要求在 NCBI BLASTP 中选择标准 **`NR` (`Non-redundant protein sequences`)** 数据库。当前 NCBI 网页默认选中的 `ClusteredNR` 会将相似序列按 90% 阈值折叠为代表簇，不利于直接检视具体命名物种记录；切换回标准 `nr`（含 `1,209,545,322` 条蛋白序列）并将 `Max target sequences` 从 `100` 提高到 `500`（保持 `BLOSUM62`、`Expect = 0.05`、`Word size = 5`、`Gap = 11/1`、`Conditional compositional score matrix adjustment` 默认不变），可在一次无偏检索中为 `Cluster 1–4` 同时捕获种级匹配与同属/同科分类广度。
2. **为什么对 `Cluster 5` (`seq068_outlet_01`) 补充基于 `Organism` 框的分层排除检索？**
   * 在主检索 `RID: GN7H9EZ2014` 中，由于公共数据库对临床重要病原菌 *Staphylococcus aureus* 的测序极度密集，前 500 条命中内有超过 488 条均为 *S. aureus* 不同菌株，导致同属近缘复合群物种（如 *S. argenteus*）及 `Staphylococcaceae` 同科姐妹属被挤出前 500 名。
   * 遵循 **Week 3 Practical 第 22 行**关于使用 `Organism` 输入框开展分类群定向检索的方法，我们依次在 `Staphylococcaceae (taxid:90964)` 范围内排除 `Staphylococcus aureus (taxid:1280)`（`RID: GN9742Z0016`）和排除 `Staphylococcus (taxid:1279)`（`RID: GN9MUAD5016`），客观恢复了被测序丰度偏倚掩盖的属内及科内姐妹分类群证据。

---

## 三、编码蛋白功能鉴定与候选分类群分析（Task 1）

### 3.1 多重独立证据确认编码蛋白为 **DNA 指导的 RNA 聚合酶 $\beta$ 亚基（RpoB）**

综合在线 BLASTP 同源序列比对、NCBI Conserved Domain Database（`CD-Search v3.21`）结构域扫描及 DAY 3 一级序列特征，100 条分离株测序区段所编码的蛋白质被确认为细菌核心管家蛋白——**DNA-directed RNA polymerase subunit beta（RpoB，基因名 `rpoB`，酶学编号 `EC 2.7.7.6`）**：

1. **全长零空位 BLASTP 同源匹配证据**：
   * 全部 5 条代表预测蛋白（`1,162–1,204 aa`）在 `nr` 数据库中的最高分命中均为细菌 `DNA-directed RNA polymerase subunit beta`，查询覆盖度（`Query Cover`）全部达到 **`100.0%`**，`E-value` 全部为 **`0.0`**，最高分比特值（`Max Score`）高达 **`2,361–2,473 bits`**，氨基酸序列一致性（`Per. Ident`）达到 **`100.00%`**（对应物种级明确注释的 `WP_` RefSeq 记录一致性为 **`99.91%–100.00%`**，`BLOSUM62` 保守替换相似度 `% Positives` 为 **`99.91%–100.00%`**）。
   * **对 DAY 3 阅读框与起始密码子选择的外部独立验证**：全部 20 条下载的 NCBI RefSeq 参考 RpoB 蛋白均与 DAY 3 按细菌遗传密码表（Table 11）从第 `1..3` 位 `TTG`/`GTG` 起始翻译所得序列在 **N 端首残基（`MAAS...`、`MVAS...`、`MATES...`、`MNNL...`、`MAGQ...`）与 C 端末残基上精确对齐**，证实 DAY 3 保留内部首个 `ATG` 上游 `47–98 aa` N 端区段及排除高 GC 组 `-1` 框反义影子 ORF 的决定完全正确。
2. **保守结构域（CDD / Pfam）与催化基序证据（Week 3 Slides 36–47）**：
   * 在 `CD-Search v3.21` 标准模式下，5 条代表蛋白均以 **`E-value = 0.0`** 完整命中细菌 RpoB 全长结构域架构 **`ArchID 11478603`**，涵盖 `PRK00405`（`rpoB` 全长原核模型，覆盖各序列第 `3–25` 至 `1127–1151` 位）、`COG0085`（转录功能类 `RpoB`）、`TIGR02013`、`cd00653`（`RNA_pol_B_RPB2` 核心结构域）以及催化裂口结构域 **`pfam00562` (`RNA_pol_Rpb2_6`，`E = 5.89e-163` 至 `0.0`)**（见图 1B）。
   * 关联标准 **Gene Ontology (GO)** 功能注释包括：分子功能 `GO:0003899`（DNA-directed 5'-3' RNA polymerase activity）、`GO:0003677`（DNA binding）、`GO:0032549`（ribonucleoside binding）；生物过程 `GO:0006351`（DNA-templated transcription）；细胞组分 `GO:0000428`（DNA-directed RNA polymerase complex）。DAY 3 发现的跨五簇 30 aa 完全保守基序 `TQQPLGGKAQFGGQRFGEMEVWALEAYGAA` 恰位于 `pfam00562` 催化活性中心裂口区。

### 3.2 五个推断序列组的蛋白鉴定、候选分类与店铺分布汇总表

> 对应数据文件：[protein_function_and_conserved_domains.csv](DAY4/results/protein_function_and_conserved_domains.csv)

| 序列组 | 代表序列 ID (长度 / GC%) | 检出店铺数 (总样本数) | `100.00%` 一致命中 Accession | 物种级最高分 `WP_` RefSeq 命中 (`Per. Ident` / `Cover` / `E`) | 候选分类归属 (`Phylum` → `Family` → `Genus` / 候选种) | CDD `PRK00405` / Pfam `pfam00562` 区间 | 食品微生物学背景与初步流行病学定位 |
| :-: | :--- | :-: | :--- | :--- | :--- | :--- | :--- |
| **`Cluster 1`** | `seq074_outlet_05`<br>(1,162 aa / 64.63%) | **8 / 8 家**<br>($n = 22$) | `WP_096163301.1`<br>(`MULTISPECIES: Brachybacterium`) | `WP_114328543.1` (*Brachybacterium alimentarium*)<br>**99.91%** / 100% / `0.0` | `Actinomycetota` → `Dermabacteraceae` → ***Brachybacterium*** (cf. *B. alimentarium*) | `19-1127` (`E=0`) /<br>`654-1045` (`5.9e-163`) | 广泛分布于全部 8 家店铺；常见乳制品/发酵肉表面共生放线菌 |
| **`Cluster 2`** | `seq033_outlet_05`<br>(1,168 aa / 66.89%) | **7 / 8 家**<br>($n = 22$) | `WP_012751038.1`<br>(*Micrococcus luteus*) | `WP_012751038.1` (*Micrococcus luteus*)<br>**100.00%** / 100% / `0.0` | `Actinomycetota` → `Micrococcaceae` → ***Micrococcus*** (cf. *M. luteus*) | `23-1136` (`E=0`) /<br>`639-1054` (`4.8e-168`) | 广泛分布于 7 家店铺；典型人体皮肤、空气与食品加工环境共生菌 |
| **`Cluster 3`** | `seq053_outlet_02`<br>(1,187 aa / 61.64%) | **6 / 8 家**<br>($n = 17$) | `WP_013582405.1`<br>(*Bifidobacterium longum*) | `WP_013582405.1` (*Bifidobacterium longum*)<br>**100.00%** / 100% / `0.0` | `Actinomycetota` → `Bifidobacteriaceae` → ***Bifidobacterium*** (cf. *B. longum*) | `25-1146` (`E=0`) /<br>`644-1064` (`3.0e-173`) | 分布于 6 家店铺；常见肠道及食品相关双歧杆菌属共生菌 |
| **`Cluster 4`** | `seq092_outlet_08`<br>(1,204 aa / 46.06%) | **8 / 8 家**<br>($n = 22$) | `WP_003641246.1`<br>(`MULTISPECIES: Lactiplantibacillus`) | `WP_058011659.1` (*Lactiplantibacillus plantarum*)<br>**99.92%** / 100% / `0.0` | `Bacillota` → `Lactobacillaceae` → ***Lactiplantibacillus*** (cf. *L. plantarum*) | `6-1151` (`E=0`) /<br>`683-1069` (`E=0`) | 广泛分布于全部 8 家店铺；肉制品腌制与发酵中极常见的乳酸菌 |
| **`Cluster 5`** | `seq068_outlet_01`<br>(1,183 aa / 38.94%) | **仅 2 / 8 家**<br>(`outlet_01`: 9, `outlet_02`: 8; $n=17$) | `WP_000918667.1`<br>(`MULTISPECIES: Staphylococcus`) | `WP_327759653.1` (*Staphylococcus aureus*)<br>**99.92%** / 100% / `0.0` | `Bacillota` → `Staphylococcaceae` → ***Staphylococcus*** (cf. *S. aureus* complex) | `3-1151` (`E=0`) /<br>`674-1069` (`E=0`) | **高度局限于 `outlet_01` 与 `outlet_02`**；经典产肠毒素肉源性急性食物中毒候选病原菌 |

---

## 四、每条代表蛋白 4 条参考序列的选择与论证（Task 2，共 20 条）

### 4.1 统一四层分类广度筛选原则（Similarity + Annotation + Taxonomic Breadth）

依据《Pipeline Analysis Brief》Step 5 与评分标准（Rubric 第 9 页高阶能力：*Justifying the selection based on similarity, annotation and taxonomic breadth*），我们制定了严格统一的三项筛选准则：
1. **序列完整性与同源性门槛**：全部候选参考序列必须为全长完整细菌 RpoB（`Query Cover = 100.0%`，`E-value = 0.0`，长度 `1,161–1,206 aa`，不含任何简并残基 `X/B/Z/J` 或内部终止符）。
2. **物种级权威注释门槛**：统一选取经过标准化注释的 **NCBI RefSeq (`WP_`)** 蛋白记录，且**必须具备明确的二名法物种名称（*Genus species*）**——主动排除 `MULTISPECIES:` 折叠条目、未定种（`sp.` / `bacterium`）、未培养宏基因组组装序列（`uncultured` / `MAG`）及截短片段（`partial`），保证下游系统发育树叶节点标签清晰可解释。
3. **四层阶梯式分类广度设计（每簇 4 条参考，全局 20 条 `accession` 零重复）**：
   * **`Ref 1`（焦点最近种匹配）**：最高分物种级 RefSeq 命中（`99.91%–100.00%` identity），锚定代表序列最可能的种级归属；
   * **`Ref 2`（同属近缘姐妹种）**：焦点种所在的种复合群或最近同属姐妹种（如 *B. tyrofermentans*、*M. endophyticus*、*B. breve*、*L. pentosus*、*S. argenteus*），直接检验单基因 `rpoB` 能否区分极近缘同属物种；
   * **`Ref 3`（同属远缘代表种）**：同一属内分歧更深的代表种（`92.74%–97.13%` identity），覆盖属内演化广度；
   * **`Ref 4`（同科姐妹属代表种）**：同一细菌科（Family）内的另一命名属代表种（*Dermabacter*、*Kocuria*、*Gardnerella*、*Pediococcus*、*Mammaliicoccus*，`86.74%–90.30%` identity），在系统发育树上检验目标属的单系性与科级演化边界（见图 1A）。

### 4.2 全部 20 条选定参考序列完整明细表（完成标准核心交付表）

> 对应数据文件：[selected_reference_sequences_table.csv](DAY4/results/selected_reference_sequences_table.csv) 及 `.tsv`；下载的参考序列 FASTA：[reference_sequences.fasta](DAY4/results/reference_sequences.fasta)（清理头信息版）与 [reference_sequences_ncbi_raw.fasta](DAY4/results/reference_sequences_ncbi_raw.fasta)（原始 NCBI 头信息版）。表中同时报告精确氨基酸一致性（`Per. Ident`）与 `BLOSUM62` 保守替换相似度（`% Positives`）。

| 簇与代表蛋白 | 槽位与层级 | Accession (`RID`) | 物种与分类阶元 (`Phylum; Family; Species`) | 长度 (aa) | 覆盖度 (`Cover`) | 一致性 (`Per. Ident`) | 相似度 (`% Positives`) | `E-value` (`Score`) | 选择理由（Similarity、Annotation 与 Taxonomic Breadth） |
| :-: | :-: | :--- | :--- | :-: | :-: | :-: | :-: | :-: | :--- |
| **`C1`**<br>`seq074_outlet_05` | `Ref 1`<br>焦点种 | **`WP_114328543.1`**<br>(`GN7H9EZ2014`) | `Actinomycetota`; `Dermabacteraceae`;<br>***Brachybacterium alimentarium*** | 1,162 | **100.0%** | **99.91%**<br>(`1161/1162`) | **99.91%**<br>(`1161/1162`) | **0.0**<br>(`2358`) | 物种级注释最高分 RefSeq 命中（仅差 1 aa）；优于无具体种名的 `MULTISPECIES` `WP_096163301.1`，代表乳酪/食品表面共生种 |
| **`C1`**<br>`seq074_outlet_05` | `Ref 2`<br>近缘同属 | **`WP_193116781.1`**<br>(`GN7H9EZ2014`) | `Actinomycetota`; `Dermabacteraceae`;<br>***Brachybacterium tyrofermentans*** | 1,162 | **100.0%** | **95.18%**<br>(`1106/1162`) | **98.11%**<br>(`1140/1162`) | **0.0**<br>(`2264`) | 同属近缘食品发酵相关种，用于检验 `seq074_outlet_05` 是否特异聚于 *B. alimentarium* 分支 |
| **`C1`**<br>`seq074_outlet_05` | `Ref 3`<br>远缘同属 | **`WP_096798595.1`**<br>(`GN7H9EZ2014`) | `Actinomycetota`; `Dermabacteraceae`;<br>***Brachybacterium ginsengisoli*** | 1,162 | **100.0%** | **95.09%**<br>(`1105/1162`) | **98.02%**<br>(`1139/1162`) | **0.0**<br>(`2266`) | 环境来源同属种，扩展 *Brachybacterium* 属内生态与系统发育取样广度 |
| **`C1`**<br>`seq074_outlet_05` | `Ref 4`<br>同科姐妹属 | **`WP_065247378.1`**<br>(`GN7H9EZ2014`) | `Actinomycetota`; `Dermabacteraceae`;<br>***Dermabacter vaginalis*** | 1,161 | **100.0%** | **87.69%**<br>(`1019/1162`) | **93.55%**<br>(`1087/1162`) | **0.0**<br>(`2080`) | `Dermabacteraceae` 科模式属 *Dermabacter* 代表，检验 *Brachybacterium* 属单系性并锚定科级边界 |
| **`C2`**<br>`seq033_outlet_05` | `Ref 1`<br>焦点种 | **`WP_012751038.1`**<br>(`GN7H9EZ2014`) | `Actinomycetota`; `Micrococcaceae`;<br>***Micrococcus luteus*** | 1,168 | **100.0%** | **100.00%**<br>(`1168/1168`) | **100.00%**<br>(`1168/1168`) | **0.0**<br>(`2385`) | 全库第 1 位精确匹配（`100.00%` 一致），属模式种，常见皮肤与肉类加工接触环境共生菌 |
| **`C2`**<br>`seq033_outlet_05` | `Ref 2`<br>近缘同属 | **`WP_184169854.1`**<br>(`GN7H9EZ2014`) | `Actinomycetota`; `Micrococcaceae`;<br>***Micrococcus endophyticus*** | 1,168 | **100.0%** | **97.60%**<br>(`1140/1168`) | **98.72%**<br>(`1153/1168`) | **0.0**<br>(`2339`) | *Micrococcus* 属内高相似近缘种，检验种级分支解析度 |
| **`C2`**<br>`seq033_outlet_05` | `Ref 3`<br>远缘同属 | **`WP_135028799.1`**<br>(`GN7H9EZ2014`) | `Actinomycetota`; `Micrococcaceae`;<br>***Micrococcus flavus*** | 1,168 | **100.0%** | **96.15%**<br>(`1123/1168`) | **98.12%**<br>(`1146/1168`) | **0.0**<br>(`2301`) | *Micrococcus* 属内较早分化的代表种，覆盖属内遗传多样性 |
| **`C2`**<br>`seq033_outlet_05` | `Ref 4`<br>同科姐妹属 | **`WP_278856784.1`**<br>(`GN7H9EZ2014`) | `Actinomycetota`; `Micrococcaceae`;<br>***Kocuria palustris*** | 1,168 | **100.0%** | **86.74%**<br>(`1014/1169`) | **92.30%**<br>(`1079/1169`) | **0.0**<br>(`2077`) | `Micrococcaceae` 科经典姐妹属 *Kocuria* 代表，检验 *Micrococcus* 在微球菌科内的单系性 |
| **`C3`**<br>`seq053_outlet_02` | `Ref 1`<br>焦点种 | **`WP_013582405.1`**<br>(`GN7H9EZ2014`) | `Actinomycetota`; `Bifidobacteriaceae`;<br>***Bifidobacterium longum*** | 1,187 | **100.0%** | **100.00%**<br>(`1187/1187`) | **100.00%**<br>(`1187/1187`) | **0.0**<br>(`2443`) | 全库第 1 位精确匹配（`100.00%` 一致），典型人体肠道及益生菌相关共生双歧杆菌 |
| **`C3`**<br>`seq053_outlet_02` | `Ref 2`<br>近缘同属 | **`WP_251868742.1`**<br>(`GN7H9EZ2014`) | `Actinomycetota`; `Bifidobacteriaceae`;<br>***Bifidobacterium breve*** | 1,187 | **100.0%** | **99.49%**<br>(`1181/1187`) | **99.75%**<br>(`1184/1187`) | **0.0**<br>(`2433`) | *B. longum* 种群最近姐妹种（仅差 6 aa），检验高保守双歧杆菌姐妹种间的分辨率 |
| **`C3`**<br>`seq053_outlet_02` | `Ref 3`<br>远缘同属 | **`WP_195546325.1`**<br>(`GN7H9EZ2014`) | `Actinomycetota`; `Bifidobacteriaceae`;<br>***Bifidobacterium adolescentis*** | 1,186 | **100.0%** | **92.74%**<br>(`1098/1184`) | **96.28%**<br>(`1140/1184`) | **0.0**<br>(`2217`) | 双歧杆菌属内另一主要演化支代表种，覆盖属内深层分歧 |
| **`C3`**<br>`seq053_outlet_02` | `Ref 4`<br>同科姐妹属 | **`WP_415694640.1`**<br>(`GN7H9EZ2014`) | `Actinomycetota`; `Bifidobacteriaceae`;<br>***Gardnerella vaginalis*** | 1,188 | **100.0%** | **90.30%**<br>(`1071/1186`) | **95.53%**<br>(`1133/1186`) | **0.0**<br>(`2226`) | `Bifidobacteriaceae` 科第二命名属代表，检验双歧杆菌科单系性及 *Gardnerella* 与 *Bifidobacterium* 的演化关系 |
| **`C4`**<br>`seq092_outlet_08` | `Ref 1`<br>焦点种 | **`WP_058011659.1`**<br>(`GN7H9EZ2014`) | `Bacillota`; `Lactobacillaceae`;<br>***Lactiplantibacillus plantarum*** | 1,204 | **100.0%** | **99.92%**<br>(`1203/1204`) | **100.00%**<br>(`1204/1204`) | **0.0**<br>(`2472`) | 物种级最高分 RefSeq 命中（仅 1 个保守氨基酸替换，`Positives = 100%`）；常见肉制品发酵乳酸菌 |
| **`C4`**<br>`seq092_outlet_08` | `Ref 2`<br>近缘同属 | **`WP_260210480.1`**<br>(`GN7H9EZ2014`) | `Bacillota`; `Lactobacillaceae`;<br>***Lactiplantibacillus pentosus*** | 1,204 | **100.0%** | **98.84%**<br>(`1190/1204`) | **99.50%**<br>(`1198/1204`) | **0.0**<br>(`2447`) | *L. plantarum* 复合群核心近缘种，检验复合群内种间区分能力 |
| **`C4`**<br>`seq092_outlet_08` | `Ref 3`<br>远缘同属 | **`WP_057706104.1`**<br>(`GN7H9EZ2014`) | `Bacillota`; `Lactobacillaceae`;<br>***Lactiplantibacillus xiangfangensis*** | 1,204 | **100.0%** | **96.35%**<br>(`1160/1204`) | **98.34%**<br>(`1184/1204`) | **0.0**<br>(`2397`) | 发酵食品来源的属内较远缘物种，提供 *Lactiplantibacillus* 属内演化广度 |
| **`C4`**<br>`seq092_outlet_08` | `Ref 4`<br>同科姐妹属 | **`WP_057807779.1`**<br>(`GN7H9EZ2014`) | `Bacillota`; `Lactobacillaceae`;<br>***Pediococcus ethanolidurans*** | 1,206 | **100.0%** | **87.63%**<br>(`1056/1205`) | **95.35%**<br>(`1149/1205`) | **0.0**<br>(`2185`) | `Lactobacillaceae` 科肉品发酵常见姐妹属 *Pediococcus* 代表，检验 *Lactiplantibacillus* 属单系性 |
| **`C5`**<br>`seq068_outlet_01` | `Ref 1`<br>焦点种 | **`WP_327759653.1`**<br>(`GN7H9EZ2014`) | `Bacillota`; `Staphylococcaceae`;<br>***Staphylococcus aureus*** | 1,183 | **100.0%** | **99.92%**<br>(`1182/1183`) | **100.00%**<br>(`1183/1183`) | **0.0**<br>(`2425`) | 主检索最高分明确物种级 `WP_` RefSeq 命中（仅 1 个保守替换，`Positives = 100%`）；典型食源性肠毒素中毒病原菌 |
| **`C5`**<br>`seq068_outlet_01` | `Ref 2`<br>近缘同属 | **`WP_031787941.1`**<br>(`GN9742Z0016`) | `Bacillota`; `Staphylococcaceae`;<br>***Staphylococcus argenteus*** | 1,183 | **100.0%** | **99.75%**<br>(`1180/1183`) | **99.92%**<br>(`1182/1183`) | **0.0**<br>(`2422`) | 经排除 *S. aureus* 检出的 ***S. aureus* 复合群**最近姐妹种（仅差 3 aa），严格评估种级病原归属的分辨边界 |
| **`C5`**<br>`seq068_outlet_01` | `Ref 3`<br>远缘同属 | **`WP_161375408.1`**<br>(`GN9742Z0016`) | `Bacillota`; `Staphylococcaceae`;<br>***Staphylococcus epidermidis*** | 1,183 | **100.0%** | **97.13%**<br>(`1149/1183`) | **99.07%**<br>(`1172/1183`) | **0.0**<br>(`2375`) | 常见人体皮肤凝固酶阴性葡萄球菌（亦见于主检索 `GN7H9EZ2014`），区分致病性 *S. aureus* 复合群与普通皮肤葡萄球菌 |
| **`C5`**<br>`seq068_outlet_01` | `Ref 4`<br>同科姐妹属 | **`WP_325889311.1`**<br>(`GN9MUAD5016`) | `Bacillota`; `Staphylococcaceae`;<br>***Mammaliicoccus sciuri*** | 1,184 | **100.0%** | **89.19%**<br>(`1056/1184`) | **95.35%**<br>(`1129/1184`) | **0.0**<br>(`2204`) | `Staphylococcaceae` 科动物/肉源姐妹属代表（原 *Staphylococcus sciuri*），检验 *Staphylococcus* 属单系性 |

![Figure 1: BLASTP % Identity / % Positives Across 4 Reference Tiers and NCBI CD-Search Conserved Domain Architecture](DAY4/results/figures/fig1_blastp_identity_coverage_and_breadth.png)

---

## 五、外群（Outgroup）选择与多维度定量论证（Task 3）

### 5.1 外群选择的演化生物学准则（Week 3 Lecture Slide 30 & PracticalWeek3.docx）

1. **谱系位置准则（Cladistic Criterion）**：本研究全部 5 条代表序列及 20 条参考序列分属 **`Actinomycetota`**（`Cluster 1–3`）和 **`Bacillota`**（`Cluster 4–5`）两个门，二者在细菌生命之树（Hug et al., 2016, *Nature Microbiology* `10.1038/nmicrobiol.2016.48`；Coleman et al., 2021, *Science* `10.1126/science.abe0511`）及最新 NCBI 原核生物界级分类中共同隶属于革兰氏阳性超群 **Terrabacteria（`Kingdom Bacillati`）**。因此，合格外群绝不能选自 `Actinomycetota` 或 `Bacillota` 内部（否则会导致内群并系并错误定根），而应选自与 `Bacillati` 互为姐妹超群的革兰氏阴性菌分支 **Gracilicutes（`Kingdom Pseudomonadati`）**。
2. **明确同源性与避免长枝吸引准则（Homology & Moderate Divergence Criterion，Week 3 Recap Slide 2）**：外群序列必须是严格直系同源的细菌单链全长 `RpoB`（`E-value = 0.0`），避免选用分化极度遥远且部分发生亚基裂分的古菌（`RpoB'/RpoB''`）或真核生物（`RPB2`）同源物，从而降低比对空位膨胀和长枝吸引（long-branch attraction）风险。

### 5.2 五个候选外群的实测定量比选表

> 对应数据文件：[outgroup_selection_and_candidates_table.csv](DAY4/results/outgroup_selection_and_candidates_table.csv) 及 `.tsv`

| 是否选为主外群 | 候选外群物种与 Accession (`RID`) | 分类阶元 (`Kingdom`; `Phylum`; `Class`) | 长度 (aa) | 对 `C1–C5` 覆盖度范围 (`E-value`) | 合并 HSP 平均一致性 / 相似度 | 26 序列 MSA 列数 (核心无空位列) | 至 `Actinomycetota` / `Bacillota` 平均 `BLOSUM62` 距离 (差值) | 25 内群及 `Actino`/`Bacillota` 单系性 | 综合评估结论 |
| :-: | :--- | :--- | :-: | :-: | :-: | :-: | :-: | :-: | :--- |
| **主外群 (选定)** | ***Escherichia coli***<br>**`WP_195184466.1`** (`GN9896B1014`) | `Pseudomonadati`; `Pseudomonadota`; `Gammaproteobacteria` | 1,342 | `88%–95%`<br>(`0.0`) | **52.03%** / **68.11%** | 1,563<br>(**1,038**) | `0.45037` / `0.42171`<br>(`0.02866`) | **全部 `True`** | **最优主外群**：明确位于 Gracilicutes 超群、物种级 `WP_` RefSeq 注释完整、同源信号最强且完美定根内群两大门分支 |
| 备选对照 1 | *Pseudomonas aeruginosa*<br>`WP_003114335.1` (`GN9896B1014`) | `Pseudomonadati`; `Pseudomonadota`; `Gammaproteobacteria` | 1,357 | `94%–96%`<br>(`0.0`) | 50.60% / 66.72% | 1,574<br>(1,036) | `0.45801` / `0.43245`<br>(`0.02557`) | **全部 `True`** | 有效同纲备选，定根拓扑与 *E. coli* 100% 一致；因序列略长且 *E. coli* K-12 为细菌 RpoB 经典基准而作为敏感性对照 |
| 备选对照 2 | *Caulobacter vibrioides*<br>`KSB87861.1` (`GN9NTCJK014`) | `Pseudomonadati`; `Pseudomonadota`; `Alphaproteobacteria` | 1,356 | `69%–96%`<br>(`0.0`) | 52.02% / 67.95% | 1,575<br>(1,033) | `0.42447` / `0.39894`<br>(`0.02553`) | **全部 `True`** | 定根拓扑一致，但全 5 簇共有记录为 GenBank 编号而非统一 `WP_` RefSeq，且在 `C3` 上局部覆盖率较低 |
| 备选对照 3 | *Bacteroides fragilis*<br>`WP_347048032.1` (`GN9NTCJK014`) | `Pseudomonadati`; `Bacteroidota`; `Bacteroidia` | 1,270 | `93%–95%`<br>(`0.0`) | 47.36% / 64.81% | 1,515<br>(1,037) | `0.49043` / `0.46869`<br>(`0.02175`) | **全部 `True`** | 定根拓扑一致，但序列一致性最低（`47.36%`）、演化距离最远（`0.4817`），不如变形菌门紧凑稳健 |
| 备选对照 4 | *Thermus* (`MULTISPECIES`)<br>`WP_011228935.1` (`GN9896B1014`) | `Thermotogati`; `Deinococcota`; `Deinococci` | 1,119 | `87%–96%`<br>(`0.0`) | 50.52% / 67.01% | 1,351<br>(1,043) | `0.49213` / `0.45839`<br>(`0.03374`) | **全部 `True`** | 虽无 SI3 插入域，但注释仅到属级（`MULTISPECIES: Thermus`），且 `Deinococcota` 在部分系统发育树中靠近 Terrabacteria |

**结构生物学细节说明**：*Escherichia coli* RpoB 全长 `1,342 aa`（比内群 `1,161–1,206 aa` 长约 `136–181 aa`），原因是 $\gamma$-变形菌纲在 RpoB C 端区域携带一段谱系特异的 **SI3（$\beta\text{i}9$）结构域插入**，这使得局部比对算法 BLASTP 将其拆分为 2–3 个共线性高分片段对（HSP，`Total Score = 1,100–1,259`，`E = 0.0`）。在全局渐进式多序列比对软件 **`Clustal Omega 1.2.4`** 中，该插入区被整齐对齐为单一连续空位块，两侧共 **`1,038` 列无空位核心同源氨基酸位点**完整保留，完全不影响下游距离计算与最大似然建树（见图 2）。

![Figure 2: Candidate Outgroup Homology Strength and ClustalO BLOSUM62 Distance Symmetry](DAY4/results/figures/fig2_outgroup_evaluation_and_distance_symmetry.png)

---

## 六、下游 DAY 5 分析兼容性预核验与证据解释边界

### 6.1 验收标准 1 验证：Python (`Clustal Omega` + `Bio.Phylo`) 与 R (`ape`) 双平台无缝衔接

为严格确保 DAY 4 导出的序列与标签不会对后续 **DAY 5（Step 6 最终蛋白 MSA 与 Step 7 有根系统发育树估计）** 造成任何阻碍，我们完成了三项实测兼容性核验（结果见 [day5_r_compatibility_summary.csv](DAY4/results/day5_r_compatibility_summary.csv) 与图 3）：
1. **FASTA 头与 Newick 解析零冲突**：[combined_26_proteins_for_day5.fasta](DAY4/results/combined_26_proteins_for_day5.fasta) 包含 `5` 条代表蛋白 + `20` 条参考蛋白 + `1` 条外群蛋白（共 **26 条唯一 ID**），全部序列仅含 20 种标准氨基酸（`0` 内部终止符、`0` 简并字符），头信息严格遵循 **Week 3 Slide 3** 去除空格、方括号 `[]`、冒号与括号，在 `Clustal Omega 1.2.4`、Biopython `Bio.Phylo` 和 R `ape::read.FASTA(..., type = "AA")` / `write.tree()` / `read.tree()` 往返测试中 **100% 零报错、零截断**。
2. **定根拓扑与单系性预检一致通过**：无论使用 Biopython `DistanceCalculator("blosum62")` + `DistanceTreeConstructor().nj()`，还是 R `ape::dist.aa()` / `BLOSUM62` + `ape::nj()` + `ape::root(..., outgroup = "WP_195184466.1_Escherichia_coli", resolve.root = TRUE)`，以 `WP_195184466.1_Escherichia_coli` 定根后均 **100% 恢复**：
   * 25 条内群序列（`Kingdom Bacillati`）的严格单系性（`TRUE`）；
   * `Actinomycetota` 门（`Cluster 1–3`，15 条）与 `Bacillota` 门（`Cluster 4–5`，10 条）各自严格互为单系姐妹群（`TRUE`）；
   * 全部 5 个科级序列组分支（`C1` `Dermabacteraceae`、`C2` `Micrococcaceae`、`C3` `Bifidobacteriaceae`、`C4` `Lactobacillaceae`、`C5` `Staphylococcaceae`）各自严格单系（`TRUE`）。
3. **值得关注的分类学细节（`Cluster 3` *Gardnerella* 与 *Bifidobacterium* 的关系）**：在初步 NJ 树上，`{seq053_outlet_02 + B. longum + B. breve}` 构成严格单系支，而同科参考种 *Gardnerella vaginalis* 与 *Bifidobacterium adolescentis* 聚于 `Bifidobacteriaceae` 内部。这一现象与近年细菌基因组系统发育研究一致——传统临床命名的 *Gardnerella* 在演化上嵌套于广义 *Bifidobacterium* 分支内部（Nouioui et al., 2018；GTDB），将在 DAY 5 正式最大似然树与 bootstrap 支持度分析中进一步检验。

![Figure 3: Preliminary Outgroup-Rooted Neighbour-Joining Verification Tree of 26 RpoB Proteins](DAY4/results/figures/fig3_preliminary_rooted_nj_verification.png)

### 6.2 当前阶段（DAY 4）的科学推断边界

1. **BLASTP 相似性与物种定界边界**：`Cluster 1, 4, 5` 在 `nr` 库中均存在 `100.00%` 一致的 `MULTISPECIES:` RefSeq 记录，且 `Cluster 5` 代表序列 `seq068_outlet_01` 与 *Staphylococcus aureus*（`99.92%`，差 1 aa）及同复合群近缘种 *Staphylococcus argenteus*（`99.75%`，差 3 aa）的 RpoB 氨基酸序列均高度接近。因此，BLASTP 单独足以**确证编码蛋白为 RpoB 并将各序列组可靠定位至属级及种复合群水平**，而各分支的确切拓扑支持度需结合 **DAY 5** 的有根系统发育树与 bootstrap 评估。
2. **食源性病原与涉事店铺的证据边界**：在全部 5 个序列组中，`Cluster 1–4`（*Brachybacterium*、*Micrococcus*、*Bifidobacterium*、*Lactiplantibacillus*）广泛分布于 6–8 家店铺，符合肉制品加工、发酵或环境常见共生菌群特征；唯有鉴定为 ***Staphylococcus aureus*（或 *S. aureus* 复合群）的 `Cluster 5` 特异性地集中出现于 `outlet_01`（9/15）和 `outlet_02`（8/15）**，与学生食用夜宵肉制品后发生急性食物中毒（典型葡萄球菌热稳定肠毒素中毒）的场景高度吻合。但严谨而言，单一管家基因 `rpoB` 序列仅能证实该分类群在 `outlet_01` 与 `outlet_02` 肉样中的存在，**不能单独证明菌株携带或表达了葡萄球菌肠毒素基因（`sea`–`see`），亦不能替代患者临床分离株全基因组同源溯源（WGS SNP typing）**。
