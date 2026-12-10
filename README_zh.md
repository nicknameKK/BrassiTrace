<div align="center">

# BrassiTrace

**基于共线性与局部证据，复核植物基因模型与表观基因缺失的命令行工具**

[![CI](https://github.com/nicknameKK/BrassiTrace/actions/workflows/ci.yml/badge.svg)](https://github.com/nicknameKK/BrassiTrace/actions/workflows/ci.yml)
[![Python](https://img.shields.io/badge/python-3.8%2B%20(%E7%BA%AF%E6%A0%87%E5%87%86%E5%BA%93)-3776AB?logo=python&logoColor=white)](https://www.python.org/)
[![Version](https://img.shields.io/badge/version-0.1.0-blue)](https://github.com/nicknameKK/BrassiTrace/releases)
[![License](https://img.shields.io/badge/license-MIT-green)](LICENSE)

[English](README.md) | **简体中文**

[快速上手](#快速上手) · [工作流程](#工作流程) · [完整用法](#完整流程) · [结果解读](#结果解读) · [更新日志](CHANGELOG.md) · [报告问题](https://github.com/nicknameKK/BrassiTrace/issues)

</div>

---

在近缘植物基因组注释中找不到某个基因时，它究竟是**注释遗漏**，还是**预期位点的序列本身发生了变异或缺失**？

**BrassiTrace** 先利用已有共线性锚点或参考侧翼序列锁定预期区间，再系统核查供体蛋白投影与目标注释重叠；对候选编码模型，还可结合 RNA-seq 剪接证据进行结构复核。

- **双工作流解耦**：支持基于共线性槽位的「基因模型复核」（`prepare` → `project` → `review`），以及可独立运行的「表观缺失审核」（`pav-audit`）。
- **面向复核的透明证据**：逐位点输出定位证据、蛋白投影一致性、剪接支持、候选分类与编码模型草案（GFF3），不做黑箱覆写。
- **Python 侧零第三方依赖**：仅依赖 Python 3.8+ 标准库，安装轻量无冲突，配合外部比对工具（`miniprot`、`minimap2`、可选 `STAR`）即可运行。
- **已在芸苔属与萝卜数据评测**：基因模型流程在白菜（*Brassica rapa*）和甘蓝（*Brassica oleracea*）上评测，表观缺失流程在萝卜（*Raphanus sativus*）上评测。

> [!NOTE]
> BrassiTrace 生成的逐位点证据表、候选分类与编码模型草案（`proposed_models.gff3`）均用于辅助人工复核与下游验证。

## 目录

- [工作流程](#工作流程)
- [安装](#安装)
- [快速上手](#快速上手)
- [运行时间与内存参考](#运行时间与内存参考)
- [准备输入](#准备输入)
- [完整流程](#完整流程)
- [输入文件格式](#输入文件格式)
- [输出文件说明](#输出文件说明)
- [结果解读](#结果解读)
- [适用范围与局限](#适用范围与局限)
- [与其他工具的关系](#与其他工具的关系)
- [常见问题](#常见问题)
- [引用](#引用)
- [参与和反馈](#参与和反馈)
- [许可](#许可)

---

## 工作流程

BrassiTrace 提供 4 个子命令，组成两条清晰的分析路径：

- **基因模型复核**：依次运行 `prepare` → `project` → `review`（`review` 必须传入首轮 STAR `SJ.out.tab`；若无 RNA-seq，可在 `project` 后直接查看 `projection_evidence.tsv`）
- **表观缺失审核**：独立运行 `pav-audit`

```mermaid
flowchart LR
  subgraph G["基因模型复核流程"]
    direction LR
    A["共线性锚点<br/>目标与供体基因组/注释"] --> B["prepare<br/>定位候选窗口并提取供体蛋白"]
    B --> C["project<br/>投影供体蛋白并核查注释重叠"]
    C --> D["review<br/>复核剪接与 CDS，导出草案"]
    S["STAR 首轮 SJ.out.tab<br/>（review 必需）"] --> D
  end

  subgraph P["表观缺失审核流程（可独立运行）"]
    direction LR
    E["表观缺失位点清单<br/>参考与目标数据"] --> F["pav-audit<br/>侧翼定位并核查局部序列与注释"]
  end
```

| 子命令 | 核心用途 | 优先查看的输出 |
| :--- | :--- | :--- |
| `prepare` | 依据 LF / MF1 / MF2 亚基因组共线性锚点定位候选窗口，并提取同槽位供体蛋白 | `donor_windows.tsv` |
| `project` | 使用 `miniprot` 将供体蛋白比对到目标窗口，汇总供体一致性与已有注释重叠 | `projection_evidence.tsv` |
| `review` | 核查候选模型的剪接位点、CDS 完整性及同链重叠，导出通过复核的编码草案 | `locus_review.tsv`、`proposed_models.gff3` |
| `pav-audit` | 利用参考侧翼序列与蛋白投影，审核 PAV 矩阵报告的表观基因缺失 | `pav_evidence.tsv`、`flank_anchors.tsv` |

---

## 安装

### 运行依赖

| 依赖项 | 是否必需 | 说明 |
| :--- | :---: | :--- |
| **Python 3.8+** | 必需 | 仅依赖 Python 标准库，无额外 Python 第三方包 |
| **[miniprot](https://github.com/lh3/miniprot)** | `project` / `pav-audit` | 供体蛋白投影；合成演示基于 `0.18-r281` 验证 |
| **[minimap2](https://github.com/lh3/minimap2)** | `pav-audit` | 参考侧翼序列定位；合成演示基于 `2.24-r1122` 验证 |
| **[STAR](https://github.com/alexdobin/STAR)** | 可选（已有合规 `SJ.out.tab` 时） | 生成 `review` 必需的首轮无注释引导 `SJ.out.tab`；若已有合规剪接表，无需安装 STAR |

### 从源码安装

建议在独立的 Python 虚拟环境中安装。离线 wheel（见 [GitHub Releases](https://github.com/nicknameKK/BrassiTrace/releases)）安装及 Windows PowerShell 命令请参考 [QUICKSTART.md](QUICKSTART.md)。

```bash
git clone https://github.com/nicknameKK/BrassiTrace.git
cd BrassiTrace

python -m pip install .

# 验证安装
brassitrace --version
brassitrace --help
brassitrace prepare --help
```

---

## 快速上手

项目内置两个本地合成演示脚本（自动在输出目录生成测试数据，无需下载外部基因组）。

> [!NOTE]
> Release 中的 wheel（`brassitrace-0.1.0-py3-none-any.whl`）和 `brassitrace-0.1.0.tar.gz` 均不包含 `examples/` 目录。如使用 Release wheel 离线安装并运行下方演示，还需从 [v0.1.0 Release](https://github.com/nicknameKK/BrassiTrace/releases/tag/v0.1.0) 下载 GitHub 自动生成的 **Source code (zip)**，或检出 `v0.1.0` 标签。

### 1. 轻量示例（仅需安装 BrassiTrace）

用于快速验证窗口提取与候选结构复核：

```bash
python examples/run_prepare_review_demo.py --output-dir demo_prepare_review
```

### 2. 端到端示例（需安装 `miniprot` 和 `minimap2`）

将 `miniprot` 与 `minimap2` 加入 `PATH` 后，在仓库根目录运行：

```bash
python examples/run_end_to_end_demo.py --output-dir demo_full
```

该示例基于一段 20 kb 的合成目标序列，依次验证：
1. 1 个候选窗口与 2 条供体蛋白的提取与投影；
2. 1 份包含 2 个 CDS 块且坐标与预期一致的 `proposed_models.gff3` 草案；
3. 1 个原位漏注候选（`annotation_gap_candidate`）。

> [!TIP]
> - 若可执行文件未加入 `PATH`，可通过 `--brassitrace`、`--miniprot` 和 `--minimap2` 显式指定路径。
> - 为避免覆盖既有结果，每次运行请指定**新的输出目录**。

---

## 运行时间与内存参考

以下为 `0.1.0.dev3` 验证作业在 LSF 集群上的实测数据（每项作业申请 8 个 CPU 槽位）。计时自输入准备完毕开始，不含排队时间、共线性／同源关系计算及 STAR 比对耗时。

| 验证作业 | 数据规模 | 运行时间 | 最大内存 |
| :--- | :--- | ---: | ---: |
| Chiifu 候选提取、投影与复核 | 从 3,307 个空槽位筛出 856 个窗口，复核 234 个窗口（剪接表已就绪） | 83 s | 475 MB |
| 萝卜表观缺失审核 | RS06 和 NJAU_05 的 102 个验证条目（含表观缺失与对照） | 64 s | 3,214 MB |

---

## 准备输入

- **基因模型复核**：需要目标与供体的基因组 FASTA、GFF3 注释、样本表 `samples.tsv`，以及预先计算的共线性锚点表 `anchors.tsv`。若需导出经转录证据复核的 GFF3 草案，另需提供目标组装上的 **STAR 首轮剪接位点表**（`SJ.out.tab`）。
- **表观缺失审核**：需要待核查位点清单 `cases.tsv`、目标样本表 `targets.tsv`、参考基因组 FASTA 及参考蛋白 FASTA；一对一同源邻基因表 `one_to_one_neighbors.tsv` 为可选补充输入。

各表的详细字段见 [输入文件格式](#输入文件格式)。

<details>
<summary><b>展开查看：使用 STAR 生成首轮 <code>SJ.out.tab</code></b></summary>

请使用与目标 GFF3 **完全一致**的基因组组装构建索引。建索引与首轮比对时，请**省略已有的 GTF/GFF 注释和剪接位点库**，确保剪接位点完全由本轮读段比对独立确定。以下为双端 RNA-seq 的 Bash 示例，内含子长度与比对阈值可按物种调整（详见 [STAR 官方手册](https://github.com/alexdobin/STAR/blob/master/doc/STARmanual.pdf)）：

```bash
mkdir -p star_index root

# 1. 构建无注释基因组索引（需使用解压后的 target.fa）
STAR --runMode genomeGenerate --runThreadN 8 \
  --genomeDir star_index --genomeFastaFiles target.fa

# 2. 首轮比对并输出 SJ.out.tab
STAR --runThreadN 8 --genomeDir star_index --twopassMode None \
  --readFilesIn root_R1.fq.gz root_R2.fq.gz --readFilesCommand zcat \
  --outFilterMultimapNmax 1 \
  --alignIntronMin 20 --alignIntronMax 100000 --alignSJoverhangMin 12 \
  --outSAMtype None --outFileNamePrefix root/
```

生成的 `root/SJ.out.tab` 通过 `--junctions root=root/SJ.out.tab` 传入 `review`。程序要求该表第 6 列（是否为已有注释的剪接位点）全部为 `0`。

</details>

---

## 完整流程

### 基因模型复核

```bash
# Step 1: 定位候选窗口并提取同槽位供体蛋白
brassitrace prepare \
  --anchors anchors.tsv \
  --samples samples.tsv \
  --output-dir prepared_windows

# Step 2: 供体蛋白投影与注释重叠统计
brassitrace project \
  --input-dir prepared_windows \
  --target-gff target.gff3.gz \
  --output-dir results/projection \
  --threads 4

# Step 3: 结合 RNA-seq 剪接证据复核结构并导出草案
brassitrace review \
  --projection results/projection/projection_evidence.tsv \
  --genome target.fa.gz \
  --target-gff target.gff3.gz \
  --junctions root=root/SJ.out.tab \
  --junctions shoot=shoot/SJ.out.tab \
  --output-dir results/review
```

**关键参数说明**
- **`prepare`**：默认要求目标窗口两侧各至少有 1 个同亚基因组锚点、每侧最多跨 5 个祖先槽位、窗口长度不超过 `100,000 bp`，且至少有 2 个供体的对应拷贝落在各自的共线区间内。试跑少量样本时可添加 `--per-subgenome 10 --controls-per-subgenome 3` 抽样候选与阳性对照。
- **`project`**：`--threads` 控制并行运行的单线程 `miniprot` 任务数；可用 `--miniprot` 指定可执行文件路径。若存在同坐标系下的修订版注释，可传入 `--revised-gff` 记录投影与修订版注释的重叠情况。
- **`review`**：按内含子坐标与链向核对剪接证据，默认要求每个剪接位点在同一文库中同时满足 **≥ 2 条唯一比对读段**与 **≥ 12 bp 最大跨剪接伸展（maximum overhang）**。`--junctions` 可重复传入多个文库，同一候选的不同剪接位点允许由不同文库分别支持。也可通过 `--candidates` 直接传入自行筛选的投影表。

---

### 表观缺失审核

`pav-audit` 先用 `minimap2` 比对参考基因两侧各 **1.5 kb、3 kb 和 6 kb** 的侧翼序列以在目标组装上定位预期区间，再用 `miniprot` 检验该区间内的参考蛋白投影。

当侧翼定位未决时，可通过 `--neighbors` 提供一对一同源邻基因作为补充定位：要求每侧至少 2 个邻基因，且目标端邻基因位于同一条序列、顺序与相对方向与参考组装一致。

```bash
brassitrace pav-audit \
  --cases cases.tsv \
  --samples targets.tsv \
  --reference reference.fa.gz \
  --donors reference_proteins.faa.gz \
  --neighbors one_to_one_neighbors.tsv \
  --output-dir results/pav_audit \
  --threads 8
```

**关键参数说明**
- `--neighbors` 为可选参数，未提供时仅基于侧翼序列定位。
- 此子命令中 `--threads` 指定每个目标样本的 `minimap2` 线程数。
- 若输入 GFF3 的父基因坐标范围未完整覆盖同链子转录本，可附加 `--normalize-parent-bounds`，自动生成范围规范化的分析用 GFF3 副本。

---

## 输入文件格式

所有表格均为 **TSV（制表符分隔）**；FASTA 与 GFF3 均支持纯文本或 `.gz` 压缩格式。目标基因组的 FASTA、GFF3 与 STAR 剪接表须保持**序列名与坐标系完全一致**。

<details>
<summary><b>共线性输入（<code>prepare</code>）</b></summary>

| 文件 | 必需／主要字段 |
| :--- | :--- |
| `samples.tsv` | `sample`、`role`、`fasta`、`gff`、`anchor_column`，以及可选的 `id_prefix` |
| `anchors.tsv` | `at_gene`、`ancestral_chr`、`ancestral_gene`、`subgenome`，以及 `anchor_column` 指定的各目标与供体样本列 |

- `samples.tsv` 须包含 1 行 `target_input` 及若干 `donor` 行；`outgroup` 与 `validation_only` 行可用于记录辅助样本。`id_prefix` 用于匹配时剥离 GFF3 基因 ID 的前缀。相对路径默认以样本表所在目录为基准，亦可通过 `--data-root` 指定根目录。
- `anchors.tsv` 中，同一祖先区块与亚基因组的行应按祖先位点顺序排列；`ancestral_gene` 为空的行将被跳过；某样本单元格为空表示该样本在该槽位缺少已注释的锚基因。

</details>

<details>
<summary><b>投影与候选结构输入（<code>project</code>、<code>review</code>）</b></summary>

`project` 可直接读取 `prepare` 的输出目录。若需自行准备输入目录，须包含以下文件：

- **`windows.tsv`**：含 `window_id`、`at_gene`、`subgenome`、`seqid`、`start_1based`、`end_1based`、`kind`。坐标为 **1 基闭区间**；`kind` 可填 `candidate` 或 `positive_control`（兼容旧版 `control`）。
- **`regions/<window_id>.fa`**：参考正向的单窗口序列 FASTA，序列 ID 须与 `window_id` 一致。
- **`queries.tsv`**：含 `window_id`、`donor`、`query_id`、`query_path`。`query_path` 指向输入目录内的单条蛋白 FASTA，且其序列 ID 与 `query_id` 一致。

若通过 `review --candidates` 传入自定义候选表，须包含：`window_id`、`at_gene`、`subgenome`、`seqid`、`start_1based`、`end_1based`、`strand`、`representative_coding_blocks_json`、`supporting_donor_ids`、`support_donors`。

</details>

<details>
<summary><b>表观缺失审核输入（<code>pav-audit</code>）</b></summary>

| 文件 | 必需／主要字段 |
| :--- | :--- |
| `cases.tsv` | `case`、`sample`、`family`、`reference_gene`、`reference_protein`、`reference_contig`、`reference_gene_start1`、`reference_gene_end1`、`reference_strand` |
| `targets.tsv` | `sample`、`genome_fasta`、`gff`（相对路径以该表所在目录为基准） |
| `one_to_one_neighbors.tsv`（可选） | `sample`、`family`，以及带 `reference_` 与 `target_` 前缀的两组 `gene`、`contig`、`start1`、`end1`、`strand` |

- `case` 须全表唯一；`reference_protein` 须与参考蛋白 FASTA 的序列标识一致；参考坐标采用 **1 基闭区间**。邻基因表中，同一样本的基因家族、参考基因与目标基因均须各自唯一。
- `cohort` 默认值为 `matrix_zero`。若包含阳性或遮蔽对照，可分别设为 `present`、`masked`，并用 `expected_gene` 指定已知注释；若包含既有断点证据的局部缺失对照，可设为 `deletion`，并填写 `prior_deletion_case`、`reference_bracket_start1` 和 `reference_bracket_end1`。

</details>

---

## 输出文件说明

| 子命令 | 输出文件 | 内容说明 |
| :--- | :--- | :--- |
| **`prepare`** | `donor_windows.tsv`、`windows.tsv`、`queries.tsv` | 候选窗口、共线性供体与投影输入清单 |
| | `query_sources.tsv`、`rejections.tsv` | 供体蛋白来源追踪与筛除原因记录 |
| | `prepare_metadata.json` | 输入路径与窗口筛选参数 |
| **`project`** | `projection_evidence.tsv` | 窗口内蛋白投影结果、供体一致性、潜在移码／内部终止及已有注释重叠 |
| | `paf/`、`runs.tsv`、`run_metadata.json` | 逐供体比对文件、运行清单与软件参数 |
| **`review`** | `locus_review.tsv`、`junction_support_by_library.tsv` | 逐位点复核结论与逐文库剪接证据明细 |
| | `proposed_models.gff3`、`summary.json` | 通过复核的候选编码模型草案及参数汇总 |
| **`pav-audit`** | `pav_evidence.tsv`、`flank_anchors.tsv`、`pav_metadata.json` | 逐位点分类结论、定位与投影证据、运行参数 |
| | `gff_parent_bounds.tsv` | GFF3 父基因边界规范化记录（无调整时仅含表头） |

> [!IMPORTANT]
> **坐标系约定**：在 `pav_evidence.tsv` 中，目标审核区间（`target_start0`、`target_end0`）采用 **0 基半开**坐标；投影 CDS 块（`projected_cds_blocks_1based`）采用 **1 基闭区间**坐标。

---

## 结果解读

### 候选编码模型（`review`）

`proposed_models.gff3` 仅收录同时满足以下条件的多外显子候选模型：
1. 所有预测剪接位点均获得合格的 RNA-seq 读段支持；
2. CDS 可完整翻译；
3. 候选及其供体支持的编码区通过同链已有 CDS 重叠检查，且拟导出草案之间无同链 CDS 冲突。

- 部分草案会沿转录方向延伸 3 bp 以补入相邻终止密码子，具体原因可在 `locus_review.tsv` 查看。
- 已进入复核但未导出至 GFF3 的位点（如单外显子候选、剪接证据不足或存在同链冲突）均保留在 `locus_review.tsv` 中供追踪。
- 导出草案的转录本边界默认取自 CDS 范围，全长转录本（UTR）边界仍需独立核查。

### 表观缺失审核（`pav-audit`）

建议先查看 `pav_evidence.tsv` 中的 `classification` 与 `locator` 列，再结合 `flank_anchors.tsv` 追溯侧翼或邻基因定位证据。

| 关键分类（`classification`） | 解读方式与后续建议 |
| :--- | :--- |
| `annotation_gap_candidate` | 预期原位存在符合阈值的完整编码投影，但目标注释中未见对应同链模型（高度疑似漏注） |
| `overlapping_existing_annotation` | 投影与已有同链 CDS 重叠；建议回查 PAV 矩阵所用的基因 ID 映射与基因家族聚类 |
| `coding_disruption_candidate` | 合格的局部比对提示存在移码或内部终止密码子，可进一步检查目标序列变异或组装质量 |
| `local_contraction_candidate` | 侧翼定位后的原位区间明显收缩，建议进一步核查缺失断点 |
| `local_deletion_with_prior_junction_support` | 区间收缩，且输入表记录了该对照已有的断点证据 |
| 未决及其他待复核分类 | 常见于锚点不足、邻基因共线性不一致、区间几何异常、缺少合格局部比对或投影不完整等情形 |

> [!NOTE]
> 若另有全基因组同源搜索或注释迁移结果，请先确认其命中坐标是否落在**预期共线区间内**，再用于解释 PAV 矩阵中的缺失；基因组其他位置的同源命中仅能说明组装中存在相似序列。

---

## 适用范围与局限

- **依赖预计算的共线性锚点**：`prepare` 直接读取预先整理的 LF / MF1 / MF2 亚基因组标签与锚点。当前评测覆盖白菜（*Brassica rapa*）、甘蓝（*Brassica oleracea*）和萝卜（*Raphanus sativus*）；扩展至其他物种或组装前，需确认锚点体系与亚基因组划分适配本流程。
- **窗口约束与召回率的权衡**：限定预期共线区间能有效避免比对落入其他古老复制拷贝，但同时也可能使部分发生重排或超出窗口范围的位点无法被调用。
- **剪接支持受限于 RNA-seq 文库**：未检出剪接证据并不必然否定基因存在，需结合采样组织、发育时期及测序深度综合解读；已获剪接支持的草案仍需复核完整转录边界。
- **PAV 判定受局部序列质量制约**：侧翼序列特异性、局部组装连续性与参考蛋白投影质量均会影响分类；定位未决或证据不足的条目会保留为待复核状态。

---

## 与其他工具的关系

| 工具 | 定位及与 BrassiTrace 的互补关系 |
| :--- | :--- |
| **[Liftoff](https://github.com/agshumate/Liftoff)** | 面向组装间的注释迁移。在我们的迁移基准中，Liftoff 恢复了更多预期位点；BrassiTrace 适合用于进一步复核其中未调用或定位存疑的位点。 |
| **[SynGAP](https://github.com/yanyew/SynGAP)** | 利用共线性补全漏注并修订基因结构。BrassiTrace 更聚焦于候选位点的精准定位、证据留痕与人工复核工作流。 |
| **[GET_PANGENES](https://github.com/Ensembl/plant-scripts/tree/master/pangenes)** | 基于全基因组比对构建泛基因集并评估基因占有情况。可将已有 PAV 矩阵中的缺失条目整理为位点清单，交由 `pav-audit` 逐一核查。 |

---

## 常见问题

<details>
<summary><b>没有 RNA-seq 数据时，可以从哪里开始？</b></summary>

可以先运行 `prepare` 和 `project`，直接基于 `projection_evidence.tsv` 评估供体蛋白投影与已有注释重叠；若准备了参考侧翼与蛋白等输入，也可独立运行 `pav-audit`。

</details>

<details>
<summary><b>为什么 <code>review</code> 要求使用 STAR 首轮（无注释引导）的 <code>SJ.out.tab</code>？</b></summary>

本流程旨在用 RNA-seq 读段独立复核候选基因结构。在建索引与首轮比对时省略已有注释和剪接位点库，可以避免待复核注释反向引导剪接比对。`review --target-gff` 仅在复核阶段用于检查同链 CDS 重叠。

</details>

<details>
<summary><b>为什么重复运行子命令时必须更换输出目录？</b></summary>

每条子命令均要求写入全新的输出目录，以防静默覆盖历史结果并保障分析可追溯。已有步骤的输出目录可直接作为后续步骤的输入继续衔接。

</details>

<details>
<summary><b>为什么部分候选模型没有导出到 <code>proposed_models.gff3</code>？</b></summary>

请检查 `locus_review.tsv` 中的 `decision`、`junction_status` 和 `cds_status` 三列，可明确区分剪接支持不足、CDS 待核查、单外显子位点或同链重叠等具体原因。

</details>

---

## 引用

如在研究中使用了 BrassiTrace，请点击 GitHub 右侧的 **「Cite this repository」**（基于 [CITATION.cff](CITATION.cff)）引用本仓库并注明版本号（`0.1.0`）。正式论文引用信息与 Zenodo 归档 DOI 将在发表后同步补充。

---

## 参与和反馈

欢迎通过 [GitHub Issues](https://github.com/nicknameKK/BrassiTrace/issues) 报告 Bug 或提出建议，也可参考 [CONTRIBUTING.md](CONTRIBUTING.md) 提交 Pull Request 改进代码或文档。

---

## 许可

本项目基于 [MIT 许可证](LICENSE) 开源。
