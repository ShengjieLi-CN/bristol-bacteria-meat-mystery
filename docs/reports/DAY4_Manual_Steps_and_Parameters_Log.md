# DAY 4 实验操作与参数实时记录日志（Manual Steps & Parameters Log）

* **课程**：BIOLM0052 Introduction to Bioinformatics (2026) — *Bristol Bacteria Meat Mystery*
* **任务阶段**：DAY 4（Step 5：使用在线 NCBI BLASTP 鉴定编码蛋白与候选细菌分类群、为每条代表蛋白筛选并下载 4 条参考序列、选择并论证外群、验证下游 DAY 5 多序列比对与建树兼容性）
* **工作区路径**：`DAY4`
* **在线工具入口**：
  * **NCBI Protein BLAST (`blastp`)**：https://blast.ncbi.nlm.nih.gov/Blast.cgi?PAGE=Proteins
  * **NCBI Conserved Domain Search (`CD-Search`)**：https://www.ncbi.nlm.nih.gov/Structure/cdd/wrpsb.cgi
  * **NCBI Protein / Taxonomy**：https://www.ncbi.nlm.nih.gov/protein/
* **记录日期**：2026-11-28

---

## 一、在线 NCBI BLASTP 与 CD-Search 手动操作全记录（Chronological Manual Steps）

严格按照作业要求（使用在线工具 `https://blast.ncbi.nlm.nih.gov/Blast.cgi?PAGE=Proteins`）与 **Week 3 实习讲义**（`PracticalWeek3.docx`、`Slides_recap_practical_Week3.pptx`、`IntroMSAProteinFunctionPrediction_BB.pptx`）的标准步骤执行全部在线检索与下载操作：

### 1.1 主检索（Run 1 — 全库 `nr` 无过滤检索 5 条代表蛋白，`RID: GN7H9EZ2014`）
1. **打开在线工具并核查页面默认参数**：
   * 访问 `https://blast.ncbi.nlm.nih.gov/Blast.cgi?PAGE=Proteins`。
   * 页面初始默认项核查记录：`Program Selection = blastp (protein-protein BLAST)`；`Database` 默认选中实验库 `ClusteredNR (clustered_nr)`；展开 `Algorithm parameters` 后可见默认 `Max target sequences = 100`、`Short queries = checked`、`Expect threshold = 0.05`、`Word size = 5`、`Max matches in a query range = 0`、`Matrix = BLOSUM62`、`Gap Costs = Existence: 11 Extension: 1`、`Compositional adjustments = Conditional compositional score matrix adjustment`、`Filter Low complexity regions = unchecked`。
2. **上传/输入查询序列与设置课件标准参数**：
   * 在 `Enter Query Sequence` 区域提交上游 `DAY3/results/representative_proteins.fasta` 的全部 5 条代表预测蛋白序列（`seq074_outlet_05` [`1,162 aa`]、`seq033_outlet_05` [`1,168 aa`]、`seq053_outlet_02` [`1,187 aa`]、`seq092_outlet_08` [`1,204 aa`]、`seq068_outlet_01` [`1,183 aa`]）。
   * 按 **Week 3 Practical (`PracticalWeek3.docx` 第 12 行)** 要求，在 `Choose Search Set` 下切换为 **Standard databases (nr etc.) -> `Non-redundant protein sequences (nr)`**（库快照日期：`Nov 26, 2026 4:49 AM`；总序列数：`1,209,545,322`；总残基数：`454,417,440,004`）。
   * 在 `Algorithm parameters` 中仅将 **`Max target sequences` 由默认 `100` 调高至 `500`**（避免单一高丰度测序物种的不同菌株占满前 100 条结果而掩盖同属其他物种和同科姐妹属），其余算法参数全部保持 NCBI `blastp` 标准默认值。
3. **提交检索与导出各代表序列结果**：
   * 点击 `BLAST` 提交任务，记录官方检索号 **`RID: GN7H9EZ2014`**（服务器提交时间：`Sat Nov 28 04:26:01 2026`）。
   * 在结果页面通过 `Select columns` 勾选显示 **`Taxid`** 列，依次切换 `Results for:` 下拉框查看全部 5 条查询序列的 `Descriptions`、`Alignments`（提取 `Identities`、`Positives` 与 `Gaps` 精确比值）及 `Taxonomy`（`Lineage` / `Organism` / `Taxonomy` 树）报告。
   * **关键实测观察**：`Cluster 1`–`Cluster 4` 在前 500 条 `nr` 命中内均已同时包含目标物种、多个同属近缘/远缘物种以及同科姐妹属；唯独 **`Cluster 5` (`seq068_outlet_01`)** 因公共数据库中金黄色葡萄球菌（*Staphylococcus aureus*）临床分离株基因组测序数量极大，500 条命中内有 488 条以上被 *S. aureus* 菌株占据（仅末端出现 3 个同属种，未能触及同科姐妹属）。

### 1.2 针对 `Cluster 5` 数据库抽样偏倚的 `Organism` 定向检索（Run 2 & Run 3）
参照 **Week 3 Practical (`PracticalWeek3.docx` 第 22 行)** 利用 `Organism` 限定框检索特定分类群同源序列的做法，补充两次定向检索以获取 `Cluster 5` 的同属近缘复合群物种与同科姐妹属参考：
1. **Run 2（同属非 *S. aureus* 物种检索，`RID: GN9742Z0016`）**：
   * 查询序列：`seq068_outlet_01`（`1,183 aa`）；数据库：`nr`；`Program = blastp`；`Max target sequences = 250`（其余默认）。
   * `Organism` 设置：第一行填入 `Staphylococcaceae (taxid:90964)`（包含），点击 `+ Add organism` 在第二行填入 `Staphylococcus aureus (taxid:1280)` 并勾选 **`exclude`**。
   * 结果：成功检出 `Staphylococcus` 属内 15 个已命名物种，包括 *S. aureus* 复合群最近姐妹种 ***Staphylococcus argenteus***（`WP_031787941.1`，`99.75%` identity，`99.92%` positives，`100%` cover，`E = 0.0`）与凝固酶阴性表皮共生代表种 ***Staphylococcus epidermidis***（`WP_161375408.1`，`97.13%` identity，`99.07%` positives，`100%` cover，`E = 0.0`）。
2. **Run 3（葡萄球菌科非 `Staphylococcus` 姐妹属检索，`RID: GN9MUAD5016`）**：
   * 查询序列：`seq068_outlet_01`；数据库：`nr`；`Program = blastp`；`Max target sequences = 100`（其余默认）。
   * `Organism` 设置：包含 `Staphylococcaceae (taxid:90964)`，并勾选 **`exclude` `Staphylococcus (taxid:1279)`**。
   * 结果：成功检出 `Staphylococcaceae` 科内的姐妹属 *Mammaliicoccus*、*Macrococcoides* 与 *Macrococcus*，从中选定动物皮肤/肉源常见姐妹属代表 ***Mammaliicoccus sciuri***（原名 *Staphylococcus sciuri*，`WP_325889311.1`，`89.19%` identity，`95.35%` positives，`100%` cover，`E = 0.0`，`1,184 aa`）。

### 1.3 外群候选同源序列的 `Organism` 定向 BLASTP 检索（Run 4 & Run 5）
由于全部 5 条代表序列均归属于革兰氏阳性菌超群 **Terrabacteria**（NCBI 正式界级分类 `Kingdom Bacillati`：含 `Actinomycetota` [`C1–C3`] 与 `Bacillota` [`C4–C5`]），按照 **Week 3 Practical** 引用的细菌生命之树（Hug et al., 2016, `10.1038/nmicrobiol.2016.48`）及 `Slides_recap_practical_Week3.pptx` 第 2 页（外群须位于内群之外、确系同源蛋白且不过度遥远），对跨越 3 个外群候选门的 5 个模式物种开展定向 BLASTP 评估：
1. **Run 4（`RID: GN9896B1014`）**：输入全部 5 条代表蛋白序列，数据库 `nr`，`Max target sequences = 100`，`Organism` 限定为 `Escherichia coli K-12 (taxid:83333)`、`Pseudomonas aeruginosa PAO1 (taxid:208964)` 与 `Thermus thermophilus HB8 (taxid:300852)`。
2. **Run 5（`RID: GN9NTCJK014`）**：输入全部 5 条代表蛋白序列，数据库 `nr`，`Max target sequences = 100`，`Organism` 限定为 `Caulobacter vibrioides (taxid:155892)` 与 `Bacteroides fragilis (taxid:817)`。

### 1.4 保守结构域注释（NCBI CD-Search）与 NCBI 完整蛋白 FASTA 序列下载
1. **保守结构域验证**：由于多序列批量 BLASTP 的新视图未内嵌展开 CDD 域注释条，在 NCBI `CD-Search`（`https://www.ncbi.nlm.nih.gov/Structure/cdd/wrpsb.cgi`，数据库 `CDSEARCH/cdd v3.21`，`Result mode = Standard`，`E-value cutoff = 0.01`，`Composition-based adjustment = yes`）中核验全部 5 条代表蛋白序列，记录蛋白架构 `ArchID 11478603`、酶学编号 `EC 2.7.7.6`、5 个 Gene Ontology 词条及 `PRK00405`、`COG0085`、`TIGR02013`、`cd00653`、`pfam00562` 的起止区间与 E-value。
2. **完整参考与外群 FASTA 下载及分类谱系核验**：通过 NCBI Protein（`https://www.ncbi.nlm.nih.gov/protein/<accessions>?report=fasta` 及 GenPept `ORGANISM` 字段）下载全部 **20 条选定参考序列**与 **5 条候选外群序列**的完整未截断 FASTA 记录及官方 `Taxid`/分类谱系，原始下载件以 `0444` 只读权限归档至 `DAY4/data/raw_blast/`。

---

## 二、环境部署与自动化分析/质控参数记录表

### 2.1 本地课件合规环境部署命令
```bash
# 1. 创建继承系统 Biopython 1.83 的虚拟环境并安装 pandas, matplotlib, scipy (Week 8)
python3 -m venv --system-site-packages DAY4/venv
DAY4/venv/bin/pip install pandas matplotlib scipy

# 2. 部署本地 Clustal Omega 1.2.4 与 R 包库（与 DAY2/DAY3 一致，免 root）
cp -a DAY3/bin DAY3/tools DAY4/
cp -a DAY2/r_lib DAY4/r_lib

# 3. 归档只读上游输入与在线 BLASTP 原始记录 (chmod 0444)
chmod 0444 DAY4/data/input/* DAY4/data/raw_blast/*
```

### 2.2 核心分析模块、参数与课件对应关系表

| 阶段步骤 | 在线工具 / 本地脚本 | 核心参数与筛选阈值 | 课件出处与方法依据 |
| :--- | :--- | :--- | :--- |
| **Step 5.1 在线 BLASTP 蛋白与分类鉴定** | NCBI Web `blastp` (`RID: GN7H9EZ2014`) + `CD-Search v3.21` | `Database = nr`；`Matrix = BLOSUM62`；`Expect = 0.05`；`Word size = 5`；`Gap = 11/1`；`Comp. adj. = Conditional`；`Max target = 500`；CDD `E <= 0.01` | **Week 3 Lecture Slides 36–47 & PracticalWeek3.docx**：结合同源比对、保守结构域（CDD/Pfam）与 GO 词条确认蛋白功能 |
| **Step 5.2 参考序列四层筛选准则** | `01_curate_blastp_and_prepare_fastas.py` | 1. 质量门槛：`Query Cover == 100%`、`E-value == 0.0`、全长完整 CDS 产物、`0` 简并或内部终止符；<br>2. 注释门槛：优先选取明确到**二名法物种级**的 `WP_` RefSeq 非冗余记录（排除 `MULTISPECIES:`、`sp.`、`bacterium`、`uncultured`、`MAG`、`partial`）；<br>3. 分类广度门槛：每簇固定 4 层（`Tier 1` 焦点最近种 + `Tier 2` 同属近缘种 + `Tier 3` 同属远缘种 + `Tier 4` 同科姐妹属），全局 20 条 `accession` 零重复 | **Pipeline Analysis Brief Step 5** & **Rubric Page 9 高阶标准** & **PracticalWeek3.docx 第 13–20 行**：兼顾高序列相似性、物种注释明确性与跨属/跨种分类广度 |
| **Step 5.3 树标签与 FASTA 头标准化** | `make_clean_tip_id()` (`Bio.SeqIO`, `SeqRecord`) | 原始 NCBI FASTA 原样保留于 `data/raw_blast/` 与 `results/*_ncbi_raw.fasta`；下游建树版清理为无空格、无方括号 `[]` 的单字段 ID（代表序列保留 `seqXXX_outlet_YY`，参考与外群统一为 `WP_XXXXXXXXX.1_Genus_species`） | **PracticalWeek3.docx 第 23 行** & **Slides_recap_practical_Week3.pptx Slide 3** & **Week 8 Section 8.3**：消除空格与特殊符号避免下游比对及建树解析出错 |
| **Step 5.4 外群定量比选与下游 MSA 预检** | `02_verify_outgroup_and_downstream_msa.py` (`clustalo 1.2.4` + `AlignIO` + `DistanceCalculator("blosum62")` + `DistanceTreeConstructor`) | `clustalo --seqtype=Protein --outfmt=fasta --output-order=input-order --threads=1`；对比 5 个候选外群在 26 序列比对上的 `BLOSUM62` 距离对称性与 NJ 定根单系性；将微小负分支截断为 `0.0` | **Week 3 Slide 2 / Slide 30 / Practical line 31** & **Week 8 Section 8.5**：验证外群既位于 `{Actinomycetota + Bacillota}` 之外，又保持适度同源性（`E = 0.0`）且不破坏内群单系性 |
| **Step 5.5 R `ape` 下游建树兼容性验证** | `03_verify_r_phylogenetics_compatibility.R` (`R 4.3.3`, `ape 5.8-1`) | 调用 `ape::read.FASTA(..., type="AA")`、`ape::dist.aa()`、`ape::nj()`、`ape::root(..., resolve.root=TRUE)`、`ape::is.monophyletic()` 及 `write.tree`/`read.tree` 往返校验 | **Week 5 Exercise 3.1–3.2 & Phylogenetics_R.pptx Slide 14**：确保 DAY 4 输出可直接无缝进入 DAY 5 的 R / Python 系统发育工作流 |
| **Step 5.6 自动化合规与全语义 QC** | `04_check_day4_qc.sh` | 校验 14 份只读输入（`0444`）、零超纲 API、CSV/TSV 全字段一致性、20 条参考与原始 BLASTP/FASTA 逐字符核对、26 条序列树兼容性及 6 项负例阻断测试 | 确保 100% 课件合规、数值零误差与一键可复现 |

---

## 三、标准四步复现命令清单

在 `DAY4/` 根目录下依次执行：

```bash
./venv/bin/python scripts/01_curate_blastp_and_prepare_fastas.py
./venv/bin/python scripts/02_verify_outgroup_and_downstream_msa.py
Rscript scripts/03_verify_r_phylogenetics_compatibility.R
bash scripts/04_check_day4_qc.sh
```
