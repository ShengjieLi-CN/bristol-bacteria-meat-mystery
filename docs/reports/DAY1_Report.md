# BIOLM0052 Pipeline Analysis Brief — DAY 1 工作报告：整理输入与序列质控

* **课程名称**：BIOLM0052 Introduction to Bioinformatics (2026)
* **项目课题**：Bristol Bacteria Meat Mystery（布里斯托尔肉制品细菌性食物中毒溯源调查）
* **工作区路径**：`DAY1/`（位于 `DAY1`）
* **完成日期**：2026-11-25（经独立复现与负例注入核验修订版）

---

## 一、DAY 1 完成标准核查清单（Checklist）

| 序号 | 任务指标 / 完成标准 | 完成状态 | 产出文件与验证结果 |
| :---: | :--- | :---: | :--- |
| 1 | **阅读 Brief 和 Rubric** | 已完成 | 梳理案件背景、4 大核心科学问题、7 步分析管线、评分维度（S/K/C/P）与高阶认知评分点（见第二节） |
| 2a | **创建 `DAY1` 工作区并建立本地 Git 仓库** | 已完成 | 建立 `DAY1/` 规范化目录结构，参照 **Week 9 课件 (`L1_github.pptx` & `GitHub_worksheet.html`)** 完成本地 `git init -b main`、开发分支 `day1-qc-analysis` 合并与 `README.md` 撰写（见第三节） |
| 2b | **关联并推送到 GitHub 远程仓库 (`git remote` / `git push`)** | 待配置远程 URL 后推送 | 当前本地环境 `git remote -v` 为空（尚未绑定外部 GitHub 远端地址）；已在 `README.md` 提供标准 `git remote add origin` 与 `git push` 命令，待绑定个人 GitHub 仓库后推送 |
| 3 | **原始数据保留（仓库内只读备份 + 外部原件保留）** | 已完成 | 根目录 `sequences_by_outlet/` 与 `sequences_by_outlet.zip` 原封不动；`DAY1/data/raw/sequences_by_outlet/` 保存完整原始输入备份并强制设置 **`0444` 只读文件权限（`chmod 444`）**，全部 100 个文件通过 SHA-256 完整性校验；仓库可脱离外部目录 100% 独立复现 |
| 4 | **用 Bash 汇集 FASTA，并给序列头添加店铺信息** | 已完成 | 脚本 `DAY1/scripts/01_prepare_fasta.sh` 默认读取仓库内 `data/raw/sequences_by_outlet/`，将 100 个文件复制到单一工作目录 `DAY1/data/processed/sequences_with_outlet/` 并汇总为 `all_sequences_combined.fasta`，序列头统一转换为 `>seqXXX_outlet_0Y` |
| 5 | **100 条序列全部可追溯到店铺** | 已完成 | 100/100 条序列头严格匹配正则 `^>seq[0-9]{3}_outlet_0[1-8]$`，唯一序列 ID 数为 100，各店铺分布（15, 15, 12, 8, 15, 11, 12, 12）与原始目录 100% 一致 |
| 6 | **检查序列数量、长度和异常字符（含异常阻断机制）** | 已完成 | 脚本 `DAY1/scripts/02_check_sequences_qc.sh` 动态统计简并碱基（`NRYSWKMBDHV`）、空位（`- . ? *`）及一切非 `ACGT` 字符，检测到任何异常时输出 `FAIL` 并返回非零退出码（`exit 1`）；实测当前 100 条序列总计 **350,233 bp** 全部为标准 `A/C/G/T`（**0** 个简并或异常字符），长度范围 **3,126–3,615 bp**（均值 **3,502.33 bp**，样本标准差 **106.00 bp**） |
| 7 | **写好样本信息表** | 已完成 | 脚本 `03_generate_sample_table_biopython.py` 默认读取仓库内 `data/raw/`，输出 `DAY1/results/sample_info_table.csv`、`.tsv` 及店铺汇总表 `outlet_summary_stats.csv`，完整 100 条样本信息表已嵌入本报告第六节 |

---

## 二、Brief 与 Rubric 深度研读及课件映射

### 2.1 案件背景与四大核心科学问题（`Pipeline Analysis Brief`）

* **流行病学场景**：布里斯托尔市中心发生多起严重食物中毒事件，患者主要为大学生，均报告食用了深夜快餐店的肉类产品。英国卫生安全局（UKHSA）与地方环境卫生团队从 **8 家快餐店（`outlet_01` – `outlet_08`）** 采集肉类样本并分离出 **100 株细菌分离株**。实验室对每株细菌的一个未知蛋白质编码区（protein-coding region）进行了测序，序列已完成质量修剪（quality-trimmed），但尚未进行功能与分类学注释。
* **四大核心调查问题**：
  1. 样本中共代表了**多少个不同的细菌序列组（distinct bacterial sequence groups）**？每个序列组分别出现在**哪些店铺**？
  2. 这些序列**编码的是什么蛋白质**？
  3. 不同的序列组分别代表**哪些细菌分类群（bacterial taxa）**？
  4. 现有的序列相似性与系统发育证据如何支持你对**疑似致病菌（likely pathogen）**及**潜在涉事店铺（implicated outlets）**的推断？

### 2.2 七步分析管线与课程课件（Week 3–9 & ESS）完全映射表

为确保作业最大限度使用目录中的教学课件与代码范式，我们将 Brief 的 7 个步骤与课件逐一对齐：

| Brief 任务步骤 | 核心操作要求 | 对应目录课件与核心章节 | 关键函数 / 代码范式 |
| :--- | :--- | :--- | :--- |
| **Step 1: Prepare the data (DAY 1)** | 用 Bash 将各店铺 FASTA 复制到单一工作目录，在序列头加入店铺名，完成数据质控与样本表 | **Week 8** `Python2_worksheet.html` (8.1–8.2, 8.6)<br>**Week 9** `L1_github.pptx` (Slides 19–43) & `GitHub_worksheet.html` | Bash `sed "s/^>\(.*\)/>\1_${outlet}/"`；Biopython `SeqIO.parse()`、`gc_fraction()`、`ambiguous_bases = set("NRYSWKMBDHV")` |
| **Step 2: Identify sequence groups** | 用 R 计算序列两两距离、PCoA 降维、按店铺着色绘图、k-means 聚类、Silhouette 轮廓系数确定最优 $k$ 值、按聚类组着色绘图并对比店铺分布 | **Week 5** `R_Phylogenetics_worksheet.html` (Exercise 1.2–1.8, 2.1–2.3)<br>**ESS** `Example3_GLMMs.Rmd`、`Example4_GLMM.Rmd`、`Example6_beetles.Rmd` | `ape::dist.dna(model="JC69")`、`cmdscale(jc_dist, k=10, eig=TRUE)`、`kmeans(pcoa_coords, centers=k, nstart=25)`、`cluster::silhouette()`、`ggplot2` + `theme_classic()` |
| **Step 3: Select representative sequences** | 从每个序列组中选择 1 条代表性序列用于下游深入分析，并论证选择依据 | **Week 5** `R_Phylogenetics_worksheet.html` (Exercise 1.3 & 3.0) + **DAY 1** 序列长度/候选阅读框预览指标 | 结合序列完整性（无明显末端截短）、到聚类中心距离最小/组内平均距离最小等因素综合论证 |
| **Step 4: Predict ORFs and translate** | 用 Python 识别每个代表序列的合理开放阅读框（ORF），选出最合适的 ORF 并翻译为蛋白质序列 | **Week 7** `Python_Week7_worksheet.html` (5.6 DNA to Protein Translation)<br>**Week 8** `Python2_worksheet.html` (Exercise 8.3 & 8.4) | `AAs`/`Base1`/`Base2`/`Base3` 密码子字典；评估候选阅读框与起止边界，翻译并导出氨基酸序列 |
| **Step 5: Investigate the bacterial taxa** | 用 BLASTP 鉴定编码蛋白；为每条代表序列选择 4 条参考序列（兼顾序列相似度、分类学广度与注释质量）；为全数据集选定 1 条外群（outgroup） | **Week 3** `IntroMSAProteinFunctionPrediction_BB.pptx` (Slides 4–34)、`Slides_recap_practical_Week3.pptx` (Slides 2–4) | 评估 E-value、Query cover、Percent identity；区分直系同源（orthologs）与旁系同源（paralogs）；选择亲缘关系适中（同源但明确位于内群之外）的外群 |
| **Step 6: Align the sequences** | 构建包含代表序列 + 参考序列 + 外群的多序列比对（MSA） | **Week 3** `PracticalWeek3.docx` & `IntroMSAProteinFunctionPrediction_BB.pptx` (Slides 12–23)<br>**Week 8** `Python2_worksheet.html` (8.5–8.6) | Clustal Omega / MUSCLE 渐进式多序列比对；检查保守结构域与两端未对齐区域 |
| **Step 7: Estimate a phylogeny** | 估计系统发育树（NJ / ML），用外群定根（rooting），绘制清晰标签的系统发育树，结合店铺分布评估致病菌证据强度与局限性 | **Week 5** `R_Phylogenetics_worksheet.html` (Exercise 3.1–3.4) & `Phylogenetics_R.pptx` (Slides 8–14)<br>**Week 3** `tree_thinking_tests.pdf` | R `ape::nj()`、`phangorn::pml()`、`optim.pml(rearrangement="NNI")`、`bootstrap.pml()`、`root_node()` / `ape::root()`；或 Biopython `DistanceCalculator("blosum62")` |

### 2.3 评分标准（Rubric）核心维度与高阶认知得分策略（`Intro2Bioinf_report_rubric.pdf`）

学校评分标准采用 0–100 分制，围绕四个核心维度展开：**Summary (S，总体达成度)**、**Knowledge (K，知识深度与广度)**、**Cognitive Skill (C，认知与批判性思维技能)** 和 **Presentation (P，科学写作、图表质量与可复现性)**。其中第 8–9 页专门列出了针对本作业的**“低阶技能（Lower-level skill）vs 高阶技能（Higher-level skill）”**区分标准：

| 评估环节 | 低阶技能（仅完成操作，~50–60 分档） | 高阶技能（冲击 72–100 分 Excellent / Outstanding 的关键） |
| :--- | :--- | :--- |
| **序列聚类 (Sequence clustering)** | 运行 k-means 聚类。 | 结合 **Silhouette 轮廓系数分析** 与 **生物学/流行病学解释** 论证聚类数 $k$ 的合理性。 |
| **代表序列选择 (Representative sequences)** | 每组随机或简单挑 1 条序列。 | 明确阐述选择标准（如：**序列长度完整未截短**、位于聚类核心、候选编码区完整），解释为何该序列适合代表整个簇。 |
| **ORF 预测 (ORF prediction)** | 识别并翻译一个 ORF。 | **评估不同候选阅读框（alternative ORFs）及起止边界**，论证所选阅读框的生物学合理性。 |
| **BLASTP 检索** | 运行相似性搜索。 | 深入解读 E-value、覆盖度与序列一致性，**评估蛋白质功能鉴定的可靠性**。 |
| **参考序列与外群选择** | 挑前 4 个 BLAST 命中。 | 基于 **序列相似度、功能注释质量（避免 hypothetical/partial）和分类学广度（taxonomic breadth）** 论证参考序列与外群的选择。 |
| **系统发育与最终综合解释** | 生成有根树并指出某个疑似致病菌。 | 严谨解读演化分支关系与 Bootstrap 支持率，**综合聚类分布、蛋白质功能与系统发育证据**，指出涉事店铺并客观评估证据强度与方法局限性（如单基因树 vs 物种树、水平基因转移 xenology、样本量限制）。 |

### 2.4 格式、匿名提交与生成式 AI 规范

1. **字数与图表限制**：报告正文不超过 **1,500 词**（不含摘要 Abstract、参考文献 References 和图注 Figure captions）；必须包含 `Abstract`、`Introduction`、`Methods`、`Results`、`Discussion`、`Conclusion`、`References` 七个章节、**GitHub 仓库链接** 以及 **3 张核心图**（按店铺着色的 PCoA 图、按序列组着色的 PCoA 图、带清晰标签的有根系统发育树）。
2. **匿名评分要求（下载说明附加原文）**：提交文件名必须包含学号且不得包含个人姓名（格式示例：`BIOLM0052_123456_Pipeline_Report.pdf`），GitHub 仓库及 README 中同样应注意保持匿名性。
3. **生成式 AI 规范（Category 3 Selective）**：允许用于初步文献检索、拼写语法检查、报告结构建议以及替代 Stack Exchange 进行函数/概念答疑；严禁直接复制粘贴与自己理解脱节的大段 AI 脚本；若使用 AI，必须在报告中致谢（Acknowledgement）并在仓库 `README.md` 中提供完整的提示词记录（Prompt Log，已补充至 `DAY1/README.md` 第六节）。

---

## 三、建立本地 Git 仓库与可独立复现的 `DAY1` 工作区架构

参照 **Week 9 课件 (`L1_github.pptx` 第 19–43 页 & `GitHub_worksheet.html`)**，我们在 `DAY1` 建立了标准化的、**可脱离外部目录独立复现**的生物信息学 Git 仓库：

### 3.1 `DAY1` 工作区目录树

```text
DAY1/
├── .git/                                      # 本地 Git 版本控制仓库（含 main 主分支与 day1-qc-analysis 开发分支合并记录）
├── .gitignore                                 # 忽略临时文件、Python 缓存及 R 历史记录
├── README.md                                  # 符合 Week 9 Slide 43 与 Brief 要求的项目说明文档（含独立复现步骤与 AI Prompt Log）
├── DAY1_Report.md                             # DAY 1 整理输入与序列质控完整报告（本文件）
├── data/
│   ├── raw/
│   │   └── sequences_by_outlet/               # 仓库内标准原始数据输入与只读备份（chmod 0444，8 个店铺子目录，100 个 .fasta 文件）
│   └── processed/
│       ├── sequences_with_outlet/             # 单一工作目录：100 个添加了店铺头信息的独立 FASTA 文件
│       ├── all_sequences_combined.fasta       # 按序列编号 (seq001..seq100) 排序的合并 Multi-FASTA 文件
│       └── all_sequences_by_outlet.fasta      # 按店铺编号 (outlet_01..outlet_08) 排序的合并 Multi-FASTA 文件
├── scripts/
│   ├── 01_prepare_fasta.sh                    # Bash 脚本：默认从仓库内 data/raw/ 读取，复制并汇集 FASTA、改写序列头 (>seqXXX_outlet_0Y)
│   ├── 02_check_sequences_qc.sh               # Bash 脚本：动态检测简并/空位/异常字符、计数与长度，异常时返回非零退出码 (exit 1)
│   └── 03_generate_sample_table_biopython.py  # Python 脚本（基于 Week 7/8 课件方法）：生成样本信息表与店铺统计表
└── results/
    ├── bash_qc_report.txt                     # Bash 命令行质控完整输出日志
    ├── sample_info_table.csv                  # 100 条序列完整样本信息表（CSV 格式）
    ├── sample_info_table.tsv                  # 100 条序列完整样本信息表（TSV 格式）
    └── outlet_summary_stats.csv               # 8 家店铺序列特征汇总统计表
```

### 3.2 原始数据保护机制与独立复现设计

1. **三层原始数据保护**：
   * **外部原件零改动**：上级目录中的 `sequences_by_outlet/` 与 `sequences_by_outlet.zip` 原封不动。
   * **文件系统级只读权限（`0444`）**：`DAY1/data/raw/sequences_by_outlet/outlet_*/*.fasta` 下的全部 100 个原始 FASTA 文件由 `01_prepare_fasta.sh` 统一设置 `chmod 444`（`-r--r--r--` 只读权限），并由 `02_check_sequences_qc.sh` 自动核查只读状态（`100 / 100`），防止任何脚本或人工误写覆盖。
   * **SHA-256 哈希校验**：`sample_info_table.csv` 记录了全部 100 个原始文件的 SHA-256 校验值，与学校 `download_manifest.json` 100% 一致。
2. **仓库独立复现能力（Standalone Reproducibility）**：
   * `01_prepare_fasta.sh`、`02_check_sequences_qc.sh` 和 `03_generate_sample_table_biopython.py` 均**默认以仓库内的 `DAY1/data/raw/sequences_by_outlet/` 作为主输入**（同时支持通过命令行参数传入自定义外部目录）。即使将 `DAY1/` 单独复制到全新的隔离目录（如 `/tmp/`）中运行，三个脚本也能直接以退出码 `0` 完成全部 105 个文件的逐字节复现。
3. **本地 Git 状态与远程 GitHub 状态区分说明**：
   * **本地 Git 仓库**：已完成初始化（`git init -b main`）、分阶段提交、开发分支 `day1-qc-analysis` 创建与合并（`git merge --no-ff`）。
   * **远程 GitHub 仓库**：当前本地环境中 `git remote -v` 为空，尚未创建或推送到远程 GitHub 服务器。待在 GitHub 网页端创建仓库后，按 `README.md` 第 4.2 节执行 `git remote add origin <URL>` 及 `git push -u origin main` 即可完成远端同步。

---

## 四、用 Bash 汇集 FASTA 并给序列头添加店铺信息

### 4.1 序列头命名规范的课件依据（为什么使用 `>seqXXX_outlet_0Y`）

在原始数据中，每个 FASTA 文件首行仅包含序列编号（例如 `sequences_by_outlet/outlet_01/seq013.fasta` 的序列头为 `>seq013`），一旦复制到同一目录或合并为单个文件，就会丢失其所属店铺信息。

在设计新序列头格式时，我们对照了 **Week 5** 和 **Week 8** 课件的数据读取机制：
1. **Week 8 (`Python2_worksheet.html` Exercise 8.1)** 明确指出：Biopython 的 `SeqIO.parse()` 在解析 FASTA 时，会将 `>` 后**第一个空格之前**的字符串作为 `SeqRecord.id`（`"id - A short identifier. This is usually the FASTA header up to the first space"`）。
2. **Week 5 (`R_Phylogenetics_worksheet.html` Exercise 1.2)** 中的示范序列标签（如 `hCoV-19_Human_Portugal_2020`）同样使用**下划线 `_` 连接样本编号与来源信息**，不含空格。

因此，如果使用空格连接（如 `>seq013 outlet_01`），在 Biopython `record.id`、R `ape::read.dna()`、Clustal Omega 以及 BLAST 中，空格后的 `outlet_01` 会被自动截断或丢弃。采用下划线连接的 **`>seq013_outlet_01`** 格式，能够确保序列 ID 与店铺来源在后续所有 R / Python / 比对 / 建树工具中**作为一个完整的唯一标识符（identifier）全程保留**。

### 4.2 Bash 核心实现代码（`DAY1/scripts/01_prepare_fasta.sh`）

```bash
# 默认优先使用仓库内部的 data/raw/sequences_by_outlet 作为输入源，确保仓库可独立复现
if [[ $# -ge 1 && -n "${1}" ]]; then
    RAW_SOURCE_DIR="$(cd "${1}" && pwd)"
elif [[ -d "${RAW_BACKUP_DIR}" ]]; then
    RAW_SOURCE_DIR="${RAW_BACKUP_DIR}"
elif [[ -d "${WORKSPACE_DIR}/sequences_by_outlet" ]]; then
    RAW_SOURCE_DIR="${WORKSPACE_DIR}/sequences_by_outlet"
fi

# 强制设置仓库内原始 FASTA 备份为只读权限 (0444)
chmod 444 "${RAW_BACKUP_DIR}"/outlet_*/*.fasta

# 遍历每个店铺目录 (outlet_01 .. outlet_08) 下的所有 FASTA 文件
for outlet_path in "${RAW_BACKUP_DIR}"/outlet_*; do
    if [[ -d "${outlet_path}" ]]; then
        outlet_name="$(basename "${outlet_path}")"
        for fasta_file in "${outlet_path}"/*.fasta; do
            filename="$(basename "${fasta_file}")"
            target_file="${SINGLE_WORK_DIR}/${filename}"

            # 1. 复制到单一工作目录 (sequences_with_outlet/)，并用 sed 在 '>' 序列头末尾追加 _outlet_XX
            sed "s/^>\(.*\)/>\\1_${outlet_name}/" "${fasta_file}" > "${target_file}"
            chmod 644 "${target_file}"

            # 2. 追加汇集到按店铺分组的 Multi-FASTA 文件
            cat "${target_file}" >> "${COMBINED_BY_OUTLET}"
            if [[ -n "$(tail -c 1 "${target_file}")" ]]; then
                echo "" >> "${COMBINED_BY_OUTLET}"
            fi
        done
    fi
done

# 3. 按序列编号 (seq001 .. seq100) 顺序汇集到主文件 all_sequences_combined.fasta
for fasta_file in "${SINGLE_WORK_DIR}"/seq*.fasta; do
    cat "${fasta_file}" >> "${COMBINED_BY_ID}"
    if [[ -n "$(tail -c 1 "${fasta_file}")" ]]; then
        echo "" >> "${COMBINED_BY_ID}"
    fi
done
```

---

## 五、序列数量、长度与异常字符检查结果

我们结合 **具备异常阻断机制的 Bash 命令行质控脚本 (`02_check_sequences_qc.sh`)** 与 **基于 Week 7/8 课件的 Python 质控脚本 (`03_generate_sample_table_biopython.py`)**，对汇集后的 100 条序列进行了全面核查。

### 5.1 序列数量与店铺可追溯性检查

* **总序列条数**：`grep -c "^>" all_sequences_combined.fasta` 结果为 **100 条**。
* **唯一性检查**：100 个原始序列 ID（`seq001` – `seq100`）全部唯一，无重复编号；100 条序列的 DNA 序列哈希值（MD5/SHA-256）也**全部唯一（100 种不同序列，无完全相同的重复序列）**。
* **100% 店铺可追溯**：`grep -E -c "^>seq[0-9]{3}_outlet_0[1-8]$" all_sequences_combined.fasta` 结果为 **100 / 100**。各店铺序列数与 `data/raw/sequences_by_outlet/` 逐店核对完全吻合：
  * `outlet_01`：**15 条**
  * `outlet_02`：**15 条**
  * `outlet_03`：**12 条**
  * `outlet_04`：**8 条**
  * `outlet_05`：**15 条**
  * `outlet_06`：**11 条**
  * `outlet_07`：**12 条**
  * `outlet_08`：**12 条**
  * **合计**：**100 条**

### 5.2 序列长度分布、密码子三联体（3 的倍数）与候选正向阅读框预览

* **总体长度特征**：
  * **总碱基数**：**350,233 bp**
  * **最短序列**：**3,126 bp**（`seq098_outlet_04`）
  * **最长序列**：**3,615 bp**（共 19 条序列达到该长度）
  * **平均长度**：**3,502.33 bp**
  * **样本标准差（Sample SD，分母 $n-1$）**：**106.00 bp**（精确值 $105.9968\text{ bp}$）
* **观察 1 —— 序列尚未经过多序列比对（Unaligned），且存在 5 个离散的主峰长度**：
  100 条序列共有 25 种不同长度，其中 **77 条序列**集中在 5 个主峰长度上，其余 **23 条序列**分布在 20 种较短长度（3,126 – 3,471 bp）上：

| 长度分类 | 序列长度 (bp) | 序列条数 | 占总样本比例 | 是否为 3 的倍数 | 对应序列 GC 含量范围 |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **主峰 1 (Modal Length 1)** | **3,615 bp** | **19 条** | 19.0% | 是 ($1205 \times 3$) | 46.00% – 46.69% |
| **主峰 2 (Modal Length 2)** | **3,564 bp** | **14 条** | 14.0% | 是 ($1188 \times 3$) | 60.86% – 62.04% |
| **主峰 3 (Modal Length 3)** | **3,552 bp** | **14 条** | 14.0% | 是 ($1184 \times 3$) | 38.51% – 40.01% |
| **主峰 4 (Modal Length 4)** | **3,507 bp** | **15 条** | 15.0% | 是 ($1169 \times 3$) | 64.93% – 66.89% |
| **主峰 5 (Modal Length 5)** | **3,489 bp** | **15 条** | 15.0% | 是 ($1163 \times 3$) | 63.14% – 64.98% |
| **其他较短长度序列（20 种长度）** | **3,126 – 3,471 bp** | **23 条** | 23.0% | **22 条为是，1 条为否** | 分布在各 GC 区间 |

* **观察 2 —— 候选正向阅读框与最长无终止片段预览（Preliminary Forward Frame Scan）**：
  * 参照 **Week 8 Exercise 8.3**，脚本对每条序列的三个正向阅读框（`+1`, `+2`, `+3`）进行翻译并按终止密码子 `*` 切分，提取**最长正向无终止氨基酸片段长度（longest forward stop-free segment）**作为 DAY 1 的初步预览指标。
  * **关于边界与术语的严谨界定**：该扫描未校验候选起始密码子边界或反向互补链，因此不能直接等同于“完整 ORF（complete ORF）”。事实上，经逐条核对：
    1. **5' 端首密码子**：100 条序列在所选候选正向框的起始位置（第 1 个三联体）均不是 `ATG`（最常见为 `TTG` [48 条] 和 `GTG` [37 条]；尽管细菌中 `TTG`/`GTG` 可作为替代起始密码子，但部分或全部序列可能是编码区内部片段或 5' 端经过质量修剪的序列）。
    2. **3' 端终止密码子**：在候选正向框中，**86 条序列**的最长无终止片段在序列 3' 末端以终止密码子（`*`）结束（片段长度恰为 $\lfloor \text{length}/3 \rfloor - 1$ 个氨基酸，无内部终止密码子）；而 **14 条较短序列**（`seq086_outlet_01`、`seq090_outlet_01`、`seq067_outlet_02`、`seq012_outlet_03`、`seq044_outlet_03`、`seq080_outlet_03`、`seq045_outlet_04`、`seq087_outlet_04`、`seq098_outlet_04`、`seq038_outlet_05`、`seq099_outlet_06`、`seq035_outlet_07`、`seq003_outlet_08`、`seq021_outlet_08`，长度均小于各自主峰长度）在 3' 末端**没有终止密码子**（片段长度等于 $\text{length}/3$ 个氨基酸），提示这些序列的 3' 端在终止密码子之前已被截短或修剪。
    3. **唯一一条非 3 倍数序列 `seq024_outlet_05`（3,439 bp，除以 3 余 1）**：在 100 条序列中，99 条序列的长度可被 3 整除且最长正向无终止片段位于 **`+1` 框**；唯独 `seq024_outlet_05` 长度为 3,439 bp，其最长正向无终止片段（1,145 aa，3' 末端带终止密码子）位于 **`+2` 框**。在当前 DAY 1 阶段（尚未进行多序列比对和 ORF 起止边界比对），这仅表明该序列相对于阅读框存在 1 bp 的相位偏移；其具体成因（如 5' 端修剪位置差异或插入缺失）需留待 Step 4（DAY 3）结合比对与完整 ORF 边界分析加以验证。

### 5.3 异常字符与碱基组成检查（动态统计与负例阻断验证）

参照 **Week 8 课件 (`Python2_worksheet.html` Exercise 8.2 & 8.5)**，`02_check_sequences_qc.sh` 对全部 100 条序列的 350,233 个核苷酸位点进行逐字符动态分类计数（标准碱基 `ACGT`、IUPAC 简并碱基 `NRYSWKMBDHV`、空位/比对符号 `- . ? *` 及其他非法字符）：

| 检查项目 | 检出数量 (bp) | 占总碱基比例 | 涉及序列条数 | 质控结论 |
| :--- | :---: | :---: | :---: | :---: |
| **腺嘌呤 (`A`)** | 83,547 bp | 23.85% | 100 / 100 | 正常标准碱基 |
| **胞嘧啶 (`C`)** | 96,872 bp | 27.66% | 100 / 100 | 正常标准碱基 |
| **鸟嘌呤 (`G`)** | 98,642 bp | 28.16% | 100 / 100 | 正常标准碱基 |
| **胸腺嘧啶 (`T`)** | 71,172 bp | 20.32% | 100 / 100 | 正常标准碱基 |
| **IUPAC 简并碱基 (`N, R, Y, S, W, K, M, B, D, H, V`)** | **0 bp** | **0.00%** | **0 / 100** | **无任何简并或未知碱基** |
| **空位或比对字符 (`-`, `.`, `?`, `*`)** | **0 bp** | **0.00%** | **0 / 100** | **无任何空位或终止符** |
| **其他非标准字符（小写字母、空白符、数字等）** | **0 bp** | **0.00%** | **0 / 100** | **无任何异常字符** |
| **总计 (`A + C + G + T`)** | **350,233 bp** | **100.00%** | **100 / 100** | **100% 通过字符纯度质控 (`PASS`, exit 0)** |

* **QC 脚本负例注入验证（Negative Control Verification）**：
  在隔离临时文件中将 `seq001_outlet_08` 的 1 个碱基替换为简并碱基 `N` 后运行 `02_check_sequences_qc.sh`，脚本准确报告 `Sequences with non-ACGT chars : 1 / 100`、`Ambiguous IUPAC bases (NRYSWKMBDHV) : 1 (across 1 sequences)`，输出 `QC SUMMARY: FAIL / CHECK REQUIRED` 并以**非零退出码 `1`** 终止，证明该脚本可作为后续管线可靠的自动化质控关卡。

### 5.4 探索性观察：GC 含量与序列长度分布特征（供 DAY 2 聚类分析检验的初步线索）

在参照 **Week 8 Exercise 8.2** 计算每条序列的 GC 含量（`gc_fraction`）后，可以观察到 100 条序列的 GC 含量分布在 **38.51% – 66.89%**（总体 **55.82%**）之间，并呈现出几个不同的数值区间：

* **38.51% – 40.01% GC 区间（17 条序列）**：主峰长度为 3,552 bp（14 条）及 3 条较短序列；在当前样本中仅见于 `outlet_01`（9 条）和 `outlet_02`（8 条）。
* **46.00% – 46.69% GC 区间（22 条序列）**：主峰长度为 3,615 bp（19 条）及 3 条较短序列；在 `outlet_01` 至 `outlet_08` 各店铺中均有出现（每店 2–4 条）。
* **60.86% – 66.89% GC 区间（61 条序列）**：包含主峰长度 3,564 bp（14 条，GC ~60.9%–62.0%）、3,489 bp（15 条，GC ~63.1%–65.0%）、3,507 bp（15 条，GC ~64.9%–66.9%）以及 17 条较短序列。

> **科学审慎声明**：上述长度主峰与 GC 含量区间仅作为 DAY 1 数据探索阶段产生的**初步观察与探索性假设（exploratory hypotheses）**。序列究竟划分为多少个演化聚类簇（$k$ 值）、各簇与快餐店铺的分布关系以及各簇所代表的细菌分类群与生态角色，**不能仅凭长度或 GC% 预先断定**，必须留待 DAY 2 的同源序列距离计算、PCoA 降维、k-means 聚类与 Silhouette 轮廓系数分析，以及 DAY 3/4 的 BLASTP 与系统发育树分析加以严格检验。

---

## 六、样本信息表（Sample Information Tables）

### 6.1 八家快餐店（`outlet_01` – `outlet_08`）样本汇总统计表

> 对应数据文件：`DAY1/results/outlet_summary_stats.csv`（注：标准差 SD 均为样本标准差，分母为 $n-1$；“最长正向无终止片段范围”为三个正向框 `+1/+2/+3` 按 `*` 切分所得最长无终止多肽片段的氨基酸数预览，正式 ORF 预测见 DAY 3）。

| 店铺编号 (`outlet_id`) | 序列数量 (`n`) | 最小长度 (bp) | 最大长度 (bp) | 平均长度 ± SD (bp) | 最低 GC (%) | 最高 GC (%) | 平均 GC ± SD (%) | 3 的倍数序列数 | 简并/异常字符数 | 最长正向无终止片段范围 (aa) | 包含的序列编号 (`sequence_ids`) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **`outlet_01`** | **15** | 3,321 | 3,615 | 3,504.40 ± 86.75 | 38.94% | 66.61% | 47.32% ± 11.39% | 15 / 15 | 0 | 1,106 – 1,204 | `seq013, seq016, seq022, seq048, seq050, seq055, seq058, seq062, seq068, seq069, seq072, seq079, seq086, seq090, seq096` |
| **`outlet_02`** | **15** | 3,417 | 3,615 | 3,537.80 ± 48.03 | 38.51% | 66.30% | 49.39% ± 11.28% | 15 / 15 | 0 | 1,138 – 1,204 | `seq020, seq026, seq031, seq034, seq036, seq041, seq053, seq054, seq063, seq065, seq067, seq077, seq085, seq094, seq095` |
| **`outlet_03`** | **12** | 3,354 | 3,615 | 3,488.00 ± 80.60 | 46.11% | 66.67% | 62.12% ± 7.41% | 12 / 12 | 0 | 1,118 – 1,204 | `seq004, seq005, seq009, seq010, seq012, seq019, seq037, seq044, seq056, seq057, seq080, seq088` |
| **`outlet_04`** | **8** | 3,126 | 3,615 | 3,428.62 ± 208.05 | 46.30% | 65.64% | 57.01% ± 8.84% | 8 / 8 | 0 | 1,042 – 1,204 | `seq006, seq015, seq042, seq045, seq064, seq087, seq098, seq100` |
| **`outlet_05`** | **15** | 3,168 | 3,615 | 3,488.67 ± 106.10 | 46.25% | 66.89% | 60.92% ± 7.83% | **14 / 15** | 0 | 1,056 – 1,204 | `seq002, seq007, seq008, seq017, seq024, seq029, seq030, seq032, seq033, seq038, seq043, seq051, seq070, seq074, seq084` |
| **`outlet_06`** | **11** | 3,210 | 3,615 | 3,505.09 ± 130.40 | 46.09% | 66.12% | 57.46% ± 8.96% | 11 / 11 | 0 | 1,069 – 1,204 | `seq011, seq023, seq028, seq040, seq047, seq059, seq076, seq082, seq089, seq091, seq099` |
| **`outlet_07`** | **12** | 3,375 | 3,615 | 3,542.25 ± 88.23 | 46.00% | 63.37% | 55.52% ± 8.32% | 12 / 12 | 0 | 1,125 – 1,204 | `seq014, seq018, seq025, seq035, seq039, seq046, seq049, seq052, seq071, seq073, seq081, seq097` |
| **`outlet_08`** | **12** | 3,312 | 3,615 | 3,493.50 ± 94.91 | 46.06% | 66.32% | 60.93% ± 7.20% | 12 / 12 | 0 | 1,103 – 1,204 | `seq001, seq003, seq021, seq027, seq060, seq061, seq066, seq075, seq078, seq083, seq092, seq093` |
| **全数据集总计** | **100** | **3,126** | **3,615** | **3,502.33 ± 106.00** | **38.51%** | **66.89%** | **55.82%** | **99 / 100** | **0** | **1,042 – 1,204** | **`seq001` – `seq100`（100% 可追溯）** |

---

### 6.2 100 条序列完整样本信息与质控溯源表（`seq001` – `seq100`）

> 对应数据文件：`DAY1/results/sample_info_table.csv` 及 `DAY1/results/sample_info_table.tsv`（表中还包含原始文件 SHA-256 校验值与 10 位序列 MD5 指纹；“候选正向框 (最长无终止片段)”列对应 CSV 中的 `best_forward_frame` 与 `longest_forward_orf_aa` 字段）。

| 序列 ID (`seq_id`) | 所属店铺 (`outlet_id`) | 新序列头 (`new_header`) | 长度 (bp) | 3 的倍数 | GC 含量 | A | C | G | T | `ATG` 数 | 异常/简并字符 | 候选正向框 (最长无终止片段) | 原始文件相对路径 (`raw_file_path`) | 质控状态 |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `seq001` | `outlet_08` | `seq001_outlet_08` | 3489 | Yes | 64.4% | 663 | 1167 | 1080 | 579 | 48 | 0 | `+1` (1162 aa) | `sequences_by_outlet/outlet_08/seq001.fasta` | `PASS` |
| `seq002` | `outlet_05` | `seq002_outlet_05` | 3489 | Yes | 63.49% | 681 | 1133 | 1082 | 593 | 50 | 0 | `+1` (1162 aa) | `sequences_by_outlet/outlet_05/seq002.fasta` | `PASS` |
| `seq003` | `outlet_08` | `seq003_outlet_08` | 3450 | Yes | 61.57% | 717 | 1122 | 1002 | 609 | 45 | 0 | `+1` (1150 aa) | `sequences_by_outlet/outlet_08/seq003.fasta` | `PASS` |
| `seq004` | `outlet_03` | `seq004_outlet_03` | 3489 | Yes | 64.8% | 666 | 1169 | 1092 | 562 | 46 | 0 | `+1` (1162 aa) | `sequences_by_outlet/outlet_03/seq004.fasta` | `PASS` |
| `seq005` | `outlet_03` | `seq005_outlet_03` | 3507 | Yes | 66.67% | 642 | 1210 | 1128 | 527 | 40 | 0 | `+1` (1168 aa) | `sequences_by_outlet/outlet_03/seq005.fasta` | `PASS` |
| `seq006` | `outlet_04` | `seq006_outlet_04` | 3507 | Yes | 64.93% | 667 | 1167 | 1110 | 563 | 41 | 0 | `+1` (1168 aa) | `sequences_by_outlet/outlet_04/seq006.fasta` | `PASS` |
| `seq007` | `outlet_05` | `seq007_outlet_05` | 3507 | Yes | 66.64% | 648 | 1208 | 1129 | 522 | 38 | 0 | `+1` (1168 aa) | `sequences_by_outlet/outlet_05/seq007.fasta` | `PASS` |
| `seq008` | `outlet_05` | `seq008_outlet_05` | 3615 | Yes | 46.33% | 1042 | 753 | 922 | 898 | 90 | 0 | `+1` (1204 aa) | `sequences_by_outlet/outlet_05/seq008.fasta` | `PASS` |
| `seq009` | `outlet_03` | `seq009_outlet_03` | 3615 | Yes | 46.69% | 1007 | 761 | 927 | 920 | 93 | 0 | `+1` (1204 aa) | `sequences_by_outlet/outlet_03/seq009.fasta` | `PASS` |
| `seq010` | `outlet_03` | `seq010_outlet_03` | 3507 | Yes | 66.55% | 647 | 1204 | 1130 | 526 | 39 | 0 | `+1` (1168 aa) | `sequences_by_outlet/outlet_03/seq010.fasta` | `PASS` |
| `seq011` | `outlet_06` | `seq011_outlet_06` | 3615 | Yes | 46.36% | 1019 | 768 | 908 | 920 | 92 | 0 | `+1` (1204 aa) | `sequences_by_outlet/outlet_06/seq011.fasta` | `PASS` |
| `seq012` | `outlet_03` | `seq012_outlet_03` | 3390 | Yes | 65.81% | 643 | 1145 | 1086 | 516 | 36 | 0 | `+1` (1130 aa) | `sequences_by_outlet/outlet_03/seq012.fasta` | `PASS` |
| `seq013` | `outlet_01` | `seq013_outlet_01` | 3552 | Yes | 39.44% | 1160 | 607 | 794 | 991 | 109 | 0 | `+1` (1183 aa) | `sequences_by_outlet/outlet_01/seq013.fasta` | `PASS` |
| `seq014` | `outlet_07` | `seq014_outlet_07` | 3387 | Yes | 62.95% | 678 | 1074 | 1058 | 577 | 55 | 0 | `+1` (1128 aa) | `sequences_by_outlet/outlet_07/seq014.fasta` | `PASS` |
| `seq015` | `outlet_04` | `seq015_outlet_04` | 3564 | Yes | 60.97% | 773 | 1141 | 1032 | 618 | 52 | 0 | `+1` (1187 aa) | `sequences_by_outlet/outlet_04/seq015.fasta` | `PASS` |
| `seq016` | `outlet_01` | `seq016_outlet_01` | 3321 | Yes | 39.93% | 1086 | 577 | 749 | 909 | 102 | 0 | `+1` (1106 aa) | `sequences_by_outlet/outlet_01/seq016.fasta` | `PASS` |
| `seq017` | `outlet_05` | `seq017_outlet_05` | 3564 | Yes | 61.08% | 758 | 1148 | 1029 | 629 | 50 | 0 | `+1` (1187 aa) | `sequences_by_outlet/outlet_05/seq017.fasta` | `PASS` |
| `seq018` | `outlet_07` | `seq018_outlet_07` | 3615 | Yes | 46.03% | 1030 | 752 | 912 | 921 | 89 | 0 | `+1` (1204 aa) | `sequences_by_outlet/outlet_07/seq018.fasta` | `PASS` |
| `seq019` | `outlet_03` | `seq019_outlet_03` | 3507 | Yes | 65.36% | 671 | 1165 | 1127 | 544 | 42 | 0 | `+1` (1168 aa) | `sequences_by_outlet/outlet_03/seq019.fasta` | `PASS` |
| `seq020` | `outlet_02` | `seq020_outlet_02` | 3417 | Yes | 40.18% | 1099 | 600 | 773 | 945 | 105 | 0 | `+1` (1138 aa) | `sequences_by_outlet/outlet_02/seq020.fasta` | `PASS` |
| `seq021` | `outlet_08` | `seq021_outlet_08` | 3471 | Yes | 66.06% | 651 | 1181 | 1112 | 527 | 40 | 0 | `+1` (1157 aa) | `sequences_by_outlet/outlet_08/seq021.fasta` | `PASS` |
| `seq022` | `outlet_01` | `seq022_outlet_01` | 3615 | Yes | 45.95% | 1021 | 752 | 909 | 933 | 95 | 0 | `+1` (1204 aa) | `sequences_by_outlet/outlet_01/seq022.fasta` | `PASS` |
| `seq023` | `outlet_06` | `seq023_outlet_06` | 3615 | Yes | 46.2% | 1013 | 748 | 922 | 932 | 97 | 0 | `+1` (1204 aa) | `sequences_by_outlet/outlet_06/seq023.fasta` | `PASS` |
| `seq024` | `outlet_05` | `seq024_outlet_05` | 3439 | **No (rem 1)** | 46.26% | 966 | 720 | 871 | 882 | 87 | 0 | `+2` (1145 aa) | `sequences_by_outlet/outlet_05/seq024.fasta` | `PASS` |
| `seq025` | `outlet_07` | `seq025_outlet_07` | 3564 | Yes | 61.9% | 753 | 1173 | 1033 | 605 | 53 | 0 | `+1` (1187 aa) | `sequences_by_outlet/outlet_07/seq025.fasta` | `PASS` |
| `seq026` | `outlet_02` | `seq026_outlet_02` | 3552 | Yes | 40.23% | 1157 | 634 | 795 | 966 | 100 | 0 | `+1` (1183 aa) | `sequences_by_outlet/outlet_02/seq026.fasta` | `PASS` |
| `seq027` | `outlet_08` | `seq027_outlet_08` | 3564 | Yes | 60.41% | 772 | 1117 | 1036 | 639 | 54 | 0 | `+1` (1187 aa) | `sequences_by_outlet/outlet_08/seq027.fasta` | `PASS` |
| `seq028` | `outlet_06` | `seq028_outlet_06` | 3615 | Yes | 46.09% | 1014 | 753 | 913 | 935 | 92 | 0 | `+1` (1204 aa) | `sequences_by_outlet/outlet_06/seq028.fasta` | `PASS` |
| `seq029` | `outlet_05` | `seq029_outlet_05` | 3489 | Yes | 64.46% | 675 | 1158 | 1091 | 565 | 46 | 0 | `+1` (1162 aa) | `sequences_by_outlet/outlet_05/seq029.fasta` | `PASS` |
| `seq030` | `outlet_05` | `seq030_outlet_05` | 3489 | Yes | 63.26% | 695 | 1125 | 1082 | 587 | 54 | 0 | `+1` (1162 aa) | `sequences_by_outlet/outlet_05/seq030.fasta` | `PASS` |
| `seq031` | `outlet_02` | `seq031_outlet_02` | 3564 | Yes | 61.62% | 756 | 1176 | 1020 | 612 | 48 | 0 | `+1` (1187 aa) | `sequences_by_outlet/outlet_02/seq031.fasta` | `PASS` |
| `seq032` | `outlet_05` | `seq032_outlet_05` | 3399 | Yes | 66.67% | 633 | 1186 | 1080 | 500 | 36 | 0 | `+1` (1132 aa) | `sequences_by_outlet/outlet_05/seq032.fasta` | `PASS` |
| `seq033` | `outlet_05` | `seq033_outlet_05` | 3507 | Yes | 66.89% | 644 | 1219 | 1127 | 517 | 36 | 0 | `+1` (1168 aa) | `sequences_by_outlet/outlet_05/seq033.fasta` | `PASS` |
| `seq034` | `outlet_02` | `seq034_outlet_02` | 3564 | Yes | 60.49% | 785 | 1127 | 1029 | 623 | 50 | 0 | `+1` (1187 aa) | `sequences_by_outlet/outlet_02/seq034.fasta` | `PASS` |
| `seq035` | `outlet_07` | `seq035_outlet_07` | 3375 | Yes | 60.89% | 731 | 1086 | 969 | 589 | 46 | 0 | `+1` (1125 aa) | `sequences_by_outlet/outlet_07/seq035.fasta` | `PASS` |
| `seq036` | `outlet_02` | `seq036_outlet_02` | 3564 | Yes | 60.3% | 788 | 1122 | 1027 | 627 | 49 | 0 | `+1` (1187 aa) | `sequences_by_outlet/outlet_02/seq036.fasta` | `PASS` |
| `seq037` | `outlet_03` | `seq037_outlet_03` | 3489 | Yes | 63.83% | 682 | 1127 | 1100 | 580 | 49 | 0 | `+1` (1162 aa) | `sequences_by_outlet/outlet_03/seq037.fasta` | `PASS` |
| `seq038` | `outlet_05` | `seq038_outlet_05` | 3168 | Yes | 66.45% | 594 | 1085 | 1020 | 469 | 32 | 0 | `+1` (1056 aa) | `sequences_by_outlet/outlet_05/seq038.fasta` | `PASS` |
| `seq039` | `outlet_07` | `seq039_outlet_07` | 3489 | Yes | 63.06% | 683 | 1120 | 1080 | 606 | 53 | 0 | `+1` (1162 aa) | `sequences_by_outlet/outlet_07/seq039.fasta` | `PASS` |
| `seq040` | `outlet_06` | `seq040_outlet_06` | 3507 | Yes | 65.9% | 661 | 1191 | 1120 | 535 | 39 | 0 | `+1` (1168 aa) | `sequences_by_outlet/outlet_06/seq040.fasta` | `PASS` |
| `seq041` | `outlet_02` | `seq041_outlet_02` | 3507 | Yes | 66.3% | 658 | 1206 | 1119 | 524 | 36 | 0 | `+1` (1168 aa) | `sequences_by_outlet/outlet_02/seq041.fasta` | `PASS` |
| `seq042` | `outlet_04` | `seq042_outlet_04` | 3615 | Yes | 46.75% | 1013 | 761 | 929 | 912 | 91 | 0 | `+1` (1204 aa) | `sequences_by_outlet/outlet_04/seq042.fasta` | `PASS` |
| `seq043` | `outlet_05` | `seq043_outlet_05` | 3507 | Yes | 66.55% | 649 | 1206 | 1128 | 524 | 38 | 0 | `+1` (1168 aa) | `sequences_by_outlet/outlet_05/seq043.fasta` | `PASS` |
| `seq044` | `outlet_03` | `seq044_outlet_03` | 3354 | Yes | 65.0% | 640 | 1137 | 1043 | 534 | 46 | 0 | `+1` (1118 aa) | `sequences_by_outlet/outlet_03/seq044.fasta` | `PASS` |
| `seq045` | `outlet_04` | `seq045_outlet_04` | 3294 | Yes | 46.3% | 914 | 692 | 833 | 855 | 81 | 0 | `+1` (1098 aa) | `sequences_by_outlet/outlet_04/seq045.fasta` | `PASS` |
| `seq046` | `outlet_07` | `seq046_outlet_07` | 3564 | Yes | 61.84% | 759 | 1169 | 1035 | 601 | 49 | 0 | `+1` (1187 aa) | `sequences_by_outlet/outlet_07/seq046.fasta` | `PASS` |
| `seq047` | `outlet_06` | `seq047_outlet_06` | 3564 | Yes | 61.53% | 753 | 1162 | 1031 | 618 | 50 | 0 | `+1` (1187 aa) | `sequences_by_outlet/outlet_06/seq047.fasta` | `PASS` |
| `seq048` | `outlet_01` | `seq048_outlet_01` | 3438 | Yes | 46.13% | 976 | 712 | 874 | 876 | 86 | 0 | `+1` (1145 aa) | `sequences_by_outlet/outlet_01/seq048.fasta` | `PASS` |
| `seq049` | `outlet_07` | `seq049_outlet_07` | 3489 | Yes | 63.37% | 689 | 1123 | 1088 | 589 | 49 | 0 | `+1` (1162 aa) | `sequences_by_outlet/outlet_07/seq049.fasta` | `PASS` |
| `seq050` | `outlet_01` | `seq050_outlet_01` | 3552 | Yes | 39.22% | 1165 | 600 | 793 | 994 | 109 | 0 | `+1` (1183 aa) | `sequences_by_outlet/outlet_01/seq050.fasta` | `PASS` |
| `seq051` | `outlet_05` | `seq051_outlet_05` | 3564 | Yes | 60.35% | 796 | 1128 | 1023 | 617 | 50 | 0 | `+1` (1187 aa) | `sequences_by_outlet/outlet_05/seq051.fasta` | `PASS` |
| `seq052` | `outlet_07` | `seq052_outlet_07` | 3615 | Yes | 46.14% | 1018 | 759 | 909 | 929 | 91 | 0 | `+1` (1204 aa) | `sequences_by_outlet/outlet_07/seq052.fasta` | `PASS` |
| `seq053` | `outlet_02` | `seq053_outlet_02` | 3564 | Yes | 61.64% | 757 | 1167 | 1030 | 610 | 47 | 0 | `+1` (1187 aa) | `sequences_by_outlet/outlet_02/seq053.fasta` | `PASS` |
| `seq054` | `outlet_02` | `seq054_outlet_02` | 3552 | Yes | 39.86% | 1162 | 609 | 807 | 974 | 107 | 0 | `+1` (1183 aa) | `sequences_by_outlet/outlet_02/seq054.fasta` | `PASS` |
| `seq055` | `outlet_01` | `seq055_outlet_01` | 3552 | Yes | 40.09% | 1150 | 615 | 809 | 978 | 107 | 0 | `+1` (1183 aa) | `sequences_by_outlet/outlet_01/seq055.fasta` | `PASS` |
| `seq056` | `outlet_03` | `seq056_outlet_03` | 3615 | Yes | 46.11% | 1022 | 753 | 914 | 926 | 92 | 0 | `+1` (1204 aa) | `sequences_by_outlet/outlet_03/seq056.fasta` | `PASS` |
| `seq057` | `outlet_03` | `seq057_outlet_03` | 3507 | Yes | 66.27% | 653 | 1207 | 1117 | 530 | 38 | 0 | `+1` (1168 aa) | `sequences_by_outlet/outlet_03/seq057.fasta` | `PASS` |
| `seq058` | `outlet_01` | `seq058_outlet_01` | 3507 | Yes | 66.61% | 656 | 1216 | 1120 | 515 | 36 | 0 | `+1` (1168 aa) | `sequences_by_outlet/outlet_01/seq058.fasta` | `PASS` |
| `seq059` | `outlet_06` | `seq059_outlet_06` | 3210 | Yes | 63.21% | 639 | 1019 | 1010 | 542 | 46 | 0 | `+1` (1069 aa) | `sequences_by_outlet/outlet_06/seq059.fasta` | `PASS` |
| `seq060` | `outlet_08` | `seq060_outlet_08` | 3339 | Yes | 64.36% | 654 | 1092 | 1057 | 536 | 51 | 0 | `+1` (1112 aa) | `sequences_by_outlet/outlet_08/seq060.fasta` | `PASS` |
| `seq061` | `outlet_08` | `seq061_outlet_08` | 3564 | Yes | 60.69% | 770 | 1133 | 1030 | 631 | 52 | 0 | `+1` (1187 aa) | `sequences_by_outlet/outlet_08/seq061.fasta` | `PASS` |
| `seq062` | `outlet_01` | `seq062_outlet_01` | 3552 | Yes | 39.61% | 1150 | 605 | 802 | 995 | 110 | 0 | `+1` (1183 aa) | `sequences_by_outlet/outlet_01/seq062.fasta` | `PASS` |
| `seq063` | `outlet_02` | `seq063_outlet_02` | 3552 | Yes | 40.12% | 1160 | 621 | 804 | 967 | 103 | 0 | `+1` (1183 aa) | `sequences_by_outlet/outlet_02/seq063.fasta` | `PASS` |
| `seq064` | `outlet_04` | `seq064_outlet_04` | 3615 | Yes | 46.47% | 1019 | 761 | 919 | 916 | 95 | 0 | `+1` (1204 aa) | `sequences_by_outlet/outlet_04/seq064.fasta` | `PASS` |
| `seq065` | `outlet_02` | `seq065_outlet_02` | 3489 | Yes | 64.37% | 679 | 1167 | 1079 | 564 | 47 | 0 | `+1` (1162 aa) | `sequences_by_outlet/outlet_02/seq065.fasta` | `PASS` |
| `seq066` | `outlet_08` | `seq066_outlet_08` | 3507 | Yes | 65.81% | 665 | 1182 | 1126 | 534 | 40 | 0 | `+1` (1168 aa) | `sequences_by_outlet/outlet_08/seq066.fasta` | `PASS` |
| `seq067` | `outlet_02` | `seq067_outlet_02` | 3471 | Yes | 40.68% | 1102 | 609 | 803 | 957 | 97 | 0 | `+1` (1157 aa) | `sequences_by_outlet/outlet_02/seq067.fasta` | `PASS` |
| `seq068` | `outlet_01` | `seq068_outlet_01` | 3552 | Yes | 38.94% | 1172 | 599 | 784 | 997 | 105 | 0 | `+1` (1183 aa) | `sequences_by_outlet/outlet_01/seq068.fasta` | `PASS` |
| `seq069` | `outlet_01` | `seq069_outlet_01` | 3507 | Yes | 66.27% | 650 | 1201 | 1123 | 533 | 38 | 0 | `+1` (1168 aa) | `sequences_by_outlet/outlet_01/seq069.fasta` | `PASS` |
| `seq070` | `outlet_05` | `seq070_outlet_05` | 3615 | Yes | 46.25% | 1017 | 762 | 910 | 926 | 91 | 0 | `+1` (1204 aa) | `sequences_by_outlet/outlet_05/seq070.fasta` | `PASS` |
| `seq071` | `outlet_07` | `seq071_outlet_07` | 3615 | Yes | 46.0% | 1033 | 754 | 909 | 919 | 93 | 0 | `+1` (1204 aa) | `sequences_by_outlet/outlet_07/seq071.fasta` | `PASS` |
| `seq072` | `outlet_01` | `seq072_outlet_01` | 3552 | Yes | 39.7% | 1152 | 605 | 805 | 990 | 103 | 0 | `+1` (1183 aa) | `sequences_by_outlet/outlet_01/seq072.fasta` | `PASS` |
| `seq073` | `outlet_07` | `seq073_outlet_07` | 3615 | Yes | 46.36% | 1022 | 750 | 926 | 917 | 93 | 0 | `+1` (1204 aa) | `sequences_by_outlet/outlet_07/seq073.fasta` | `PASS` |
| `seq074` | `outlet_05` | `seq074_outlet_05` | 3489 | Yes | 64.63% | 664 | 1157 | 1098 | 570 | 52 | 0 | `+1` (1162 aa) | `sequences_by_outlet/outlet_05/seq074.fasta` | `PASS` |
| `seq075` | `outlet_08` | `seq075_outlet_08` | 3312 | Yes | 64.86% | 643 | 1106 | 1042 | 521 | 46 | 0 | `+1` (1103 aa) | `sequences_by_outlet/outlet_08/seq075.fasta` | `PASS` |
| `seq076` | `outlet_06` | `seq076_outlet_06` | 3489 | Yes | 63.51% | 683 | 1127 | 1089 | 590 | 51 | 0 | `+1` (1162 aa) | `sequences_by_outlet/outlet_06/seq076.fasta` | `PASS` |
| `seq077` | `outlet_02` | `seq077_outlet_02` | 3552 | Yes | 38.51% | 1170 | 580 | 788 | 1014 | 107 | 0 | `+1` (1183 aa) | `sequences_by_outlet/outlet_02/seq077.fasta` | `PASS` |
| `seq078` | `outlet_08` | `seq078_outlet_08` | 3615 | Yes | 46.17% | 1022 | 749 | 920 | 924 | 93 | 0 | `+1` (1204 aa) | `sequences_by_outlet/outlet_08/seq078.fasta` | `PASS` |
| `seq079` | `outlet_01` | `seq079_outlet_01` | 3552 | Yes | 40.26% | 1151 | 622 | 808 | 971 | 107 | 0 | `+1` (1183 aa) | `sequences_by_outlet/outlet_01/seq079.fasta` | `PASS` |
| `seq080` | `outlet_03` | `seq080_outlet_03` | 3387 | Yes | 64.75% | 657 | 1125 | 1068 | 537 | 38 | 0 | `+1` (1129 aa) | `sequences_by_outlet/outlet_03/seq080.fasta` | `PASS` |
| `seq081` | `outlet_07` | `seq081_outlet_07` | 3615 | Yes | 46.11% | 1014 | 751 | 916 | 934 | 92 | 0 | `+1` (1204 aa) | `sequences_by_outlet/outlet_07/seq081.fasta` | `PASS` |
| `seq082` | `outlet_06` | `seq082_outlet_06` | 3489 | Yes | 64.6% | 666 | 1168 | 1086 | 569 | 50 | 0 | `+1` (1162 aa) | `sequences_by_outlet/outlet_06/seq082.fasta` | `PASS` |
| `seq083` | `outlet_08` | `seq083_outlet_08` | 3489 | Yes | 64.4% | 663 | 1149 | 1098 | 579 | 51 | 0 | `+1` (1162 aa) | `sequences_by_outlet/outlet_08/seq083.fasta` | `PASS` |
| `seq084` | `outlet_05` | `seq084_outlet_05` | 3489 | Yes | 64.43% | 671 | 1162 | 1086 | 570 | 50 | 0 | `+1` (1162 aa) | `sequences_by_outlet/outlet_05/seq084.fasta` | `PASS` |
| `seq085` | `outlet_02` | `seq085_outlet_02` | 3615 | Yes | 46.83% | 1025 | 768 | 925 | 897 | 87 | 0 | `+1` (1204 aa) | `sequences_by_outlet/outlet_02/seq085.fasta` | `PASS` |
| `seq086` | `outlet_01` | `seq086_outlet_01` | 3324 | Yes | 65.55% | 624 | 1118 | 1061 | 521 | 39 | 0 | `+1` (1108 aa) | `sequences_by_outlet/outlet_01/seq086.fasta` | `PASS` |
| `seq087` | `outlet_04` | `seq087_outlet_04` | 3144 | Yes | 63.61% | 615 | 1030 | 970 | 529 | 48 | 0 | `+1` (1048 aa) | `sequences_by_outlet/outlet_04/seq087.fasta` | `PASS` |
| `seq088` | `outlet_03` | `seq088_outlet_03` | 3489 | Yes | 63.54% | 688 | 1130 | 1087 | 584 | 46 | 0 | `+1` (1162 aa) | `sequences_by_outlet/outlet_03/seq088.fasta` | `PASS` |
| `seq089` | `outlet_06` | `seq089_outlet_06` | 3507 | Yes | 66.12% | 663 | 1211 | 1108 | 525 | 37 | 0 | `+1` (1168 aa) | `sequences_by_outlet/outlet_06/seq089.fasta` | `PASS` |
| `seq090` | `outlet_01` | `seq090_outlet_01` | 3438 | Yes | 62.25% | 704 | 1094 | 1046 | 594 | 52 | 0 | `+1` (1146 aa) | `sequences_by_outlet/outlet_01/seq090.fasta` | `PASS` |
| `seq091` | `outlet_06` | `seq091_outlet_06` | 3615 | Yes | 46.53% | 1009 | 760 | 922 | 924 | 93 | 0 | `+1` (1204 aa) | `sequences_by_outlet/outlet_06/seq091.fasta` | `PASS` |
| `seq092` | `outlet_08` | `seq092_outlet_08` | 3615 | Yes | 46.06% | 1006 | 761 | 904 | 944 | 91 | 0 | `+1` (1204 aa) | `sequences_by_outlet/outlet_08/seq092.fasta` | `PASS` |
| `seq093` | `outlet_08` | `seq093_outlet_08` | 3507 | Yes | 66.32% | 653 | 1209 | 1117 | 528 | 36 | 0 | `+1` (1168 aa) | `sequences_by_outlet/outlet_08/seq093.fasta` | `PASS` |
| `seq094` | `outlet_02` | `seq094_outlet_02` | 3552 | Yes | 39.39% | 1151 | 609 | 790 | 1002 | 109 | 0 | `+1` (1183 aa) | `sequences_by_outlet/outlet_02/seq094.fasta` | `PASS` |
| `seq095` | `outlet_02` | `seq095_outlet_02` | 3552 | Yes | 40.29% | 1152 | 624 | 807 | 969 | 110 | 0 | `+1` (1183 aa) | `sequences_by_outlet/outlet_02/seq095.fasta` | `PASS` |
| `seq096` | `outlet_01` | `seq096_outlet_01` | 3552 | Yes | 39.89% | 1159 | 626 | 791 | 976 | 105 | 0 | `+1` (1183 aa) | `sequences_by_outlet/outlet_01/seq096.fasta` | `PASS` |
| `seq097` | `outlet_07` | `seq097_outlet_07` | 3564 | Yes | 61.64% | 754 | 1161 | 1036 | 613 | 47 | 0 | `+1` (1187 aa) | `sequences_by_outlet/outlet_07/seq097.fasta` | `PASS` |
| `seq098` | `outlet_04` | `seq098_outlet_04` | 3126 | Yes | 65.64% | 603 | 1057 | 995 | 471 | 33 | 0 | `+1` (1042 aa) | `sequences_by_outlet/outlet_04/seq098.fasta` | `PASS` |
| `seq099` | `outlet_06` | `seq099_outlet_06` | 3330 | Yes | 62.04% | 695 | 1108 | 958 | 569 | 46 | 0 | `+1` (1110 aa) | `sequences_by_outlet/outlet_06/seq099.fasta` | `PASS` |
| `seq100` | `outlet_04` | `seq100_outlet_04` | 3564 | Yes | 61.39% | 757 | 1157 | 1031 | 619 | 50 | 0 | `+1` (1187 aa) | `sequences_by_outlet/outlet_04/seq100.fasta` | `PASS` |

---

## 七、Git 版本控制状态、独立复现验证与后续计划（Next Steps for Day 2）

1. **本地 Git 仓库与远程 GitHub 状态**：
   * **本地 Git 仓库**：已在 `DAY1/` 目录下初始化 Git 仓库（`main` 分支），并按照 **Week 9 (`L1_github.pptx` & `GitHub_worksheet.html`)** 规范完成了原始数据只读备份、Bash 预处理脚本、具备阻断能力的 Bash QC 脚本、Python 样本信息表生成脚本、质控结果及 `README.md` / `DAY1_Report.md` 的版本提交。
   * **远程 GitHub 仓库**：当前本地 `git remote -v` 为空，待在 GitHub 创建远端仓库后，使用 `README.md` 中的 `git remote add origin <URL>` 与 `git push -u origin main` 推送。
2. **DAY 2 衔接计划（Step 2: Identify sequence groups）**：
   * 基于 DAY 1 质控结果（100 条序列长度在 3,126–3,615 bp 之间，存在末端长度差异），进入 R 语言分析阶段（参照 **Week 5 `R_Phylogenetics_worksheet.html` Exercise 1 & 2** 和 **ESS `Example3`/`Example4`**）：计算序列两两演化距离矩阵，执行 `cmdscale()` 主坐标分析（PCoA）、`kmeans()` 聚类及 `cluster::silhouette()` 轮廓分析，绘制按店铺着色和按推断序列组着色的两张 PCoA 图，并检验 DAY 1 观察到的序列长度/GC 分布特征与序列聚类的对应关系。
