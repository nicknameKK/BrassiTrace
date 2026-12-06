# BrassiTrace

![Python](https://img.shields.io/badge/python-3.8%2B-blue)

**帮你把植物基因组注释里"漏掉的、错掉的基因"一个个找回来的命令行工具。**

做基因组注释的人大概都遇到过这种事：同一个基因，在亲缘关系很近的物种里都有，偏偏在你手上的组装里"不见了"。是真的丢了，还是当初没注释出来？BrassiTrace 就是为回答这个问题而写的。

它借助已经算好的共线性锚点，先找出"这里本该有个基因"的位置，再拿近缘物种的蛋白去比对、用 RNA-seq 的剪接信息核对，最后给你一份可以直接拿去复核的候选结构。

> 说明：BrassiTrace 给出的是**待人工复核的候选结果**，用来帮你缩小范围、节省时间，不是最终的注释结论。

## 目录

- [它能做什么](#它能做什么)
- [安装](#安装)
- [快速上手](#快速上手)
- [完整流程](#完整流程)
- [输入文件格式](#输入文件格式)
- [输出文件说明](#输出文件说明)
- [常见问题](#常见问题)
- [参与和反馈](#参与和反馈)
- [引用与许可](#引用与许可)

## 它能做什么

BrassiTrace 有四个子命令，可以串起来用，也可以单独用：

| 子命令 | 它帮你做什么 |
| --- | --- |
| `prepare` | 利用预先算好的 LF、MF1、MF2 共线性锚点，找出候选区间，并提取供体物种的蛋白 |
| `project` | 把这些蛋白比对到目标基因组的候选区间，逐位点报告证据 |
| `review` | 核对 RNA-seq 剪接证据，生成待审核的编码区模型（GFF3） |
| `pav-audit` | 对拷贝数矩阵或泛基因组分析中报告的"缺失"位点，追查基因组和注释上的证据 |

## 安装

**需要：**

- Python 3.8 或以上
- 本机能运行的 [miniprot](https://github.com/lh3/miniprot)（我们试跑用的是 0.18-r281）
- 如果要用 `pav-audit`，还需要 [minimap2](https://github.com/lh3/minimap2)

**安装：**

```bash
python -m pip install .
```

> 如果你拿到的是安装包（比如在没有网络的机器上，或者用 Windows），请先看一眼 [QUICKSTART.md](QUICKSTART.md)，里面有离线安装、PowerShell 安装，以及两个合成示例的命令。

装好之后，可以用下面的命令看看有哪些参数，每个子命令都一样用法：

```bash
brassitrace --help
brassitrace prepare --help
```

## 快速上手

不想先准备数据？我们带了一个小例子，几分钟就能跑通整个流程。

把 BrassiTrace 装好，并确保 [miniprot](https://github.com/lh3/miniprot) 和 [minimap2](https://github.com/lh3/minimap2) 都在 `PATH` 里，然后在项目根目录运行：

```bash
python examples/run_end_to_end_demo.py --output-dir demo_run
```

这个例子会自动造一个 20 kb 的合成基因组、一张启用两个供体的样本表和一个模拟的剪接位点，然后依次跑完 `prepare`、`project`、`review` 和 `pav-audit`。跑完后你会看到：

- 一个目标窗口、两个供体蛋白
- 一份双外显子的 GFF3 草案，CDS 坐标与预期完全一致
- 一个 PAV 原位漏注候选

几个小提示：

- 每次运行请换一个新的输出目录。
- 如果可执行文件不在 `PATH` 里，可以用 `--brassitrace`、`--miniprot`、`--minimap2` 手动指定路径。
- 如果你的环境里只装了 BrassiTrace，没有 miniprot 等工具，可以先跑一个更小的安装检查：

  ```bash
  python examples/run_prepare_review_demo.py --output-dir prepare_review_demo_run
  ```

  它用的是预先准备好的比对和剪接输入，会检查候选区间生成和结构复核是否正常。

## 完整流程

下面是处理真实数据的典型流程：

```bash
# 1. 找候选区间、提取供体蛋白
brassitrace prepare \
  --anchors anchors.tsv \
  --samples samples.tsv \
  --output-dir prepared_windows

# 2. 把供体蛋白比对到目标基因组
brassitrace project \
  --input-dir prepared_windows \
  --target-gff target.gff3.gz \
  --output-dir results/projection \
  --threads 4

# 3. 用 RNA-seq 剪接信息复核，生成编码区草案
brassitrace review \
  --projection results/projection/projection_evidence.tsv \
  --genome target.fa.gz \
  --target-gff target.gff3.gz \
  --junctions root=root/SJ.out.tab \
  --junctions shoot=shoot/SJ.out.tab \
  --output-dir results/review
```

常用选项：

- `--miniprot`：指定 miniprot 可执行文件的位置。
- `--threads`：同时运行多少个比对任务（每个比对本身是单线程的）。
- `--revised-gff`：如果你有同一套组装坐标系下的修订版注释，加上它可以生成交叉验证证据。

### `prepare`：找出"这里该有个基因"的地方

默认的筛选规则是：

- 目标基因组的缺口两侧，各要有一个**同亚基因组**的锚点；
- 每侧最多相隔 5 个祖先槽位；
- 缺口最长 100,000 bp；
- 至少有 2 个供体，它们的对应拷贝落在各自的同一对锚点之间。

输出里会分别记录"有锚点支持的供体数""可翻译的蛋白数"和"比对支持的供体数"，方便你判断证据有多扎实。

默认会处理全部候选。只想先试试水的话，可以加上：

```bash
--per-subgenome 10 --controls-per-subgenome 3
```

### `project`：看供体蛋白落在哪里

可以直接把 `prepare` 的输出目录交给它。如果你想用自己准备的数据，目录结构见下方[投影输入](#投影输入project)。

### `review`：用 RNA-seq 把关

`review` 读取的是 STAR **首轮**比对产生的 `SJ.out.tab`（要求与目标 FASTA 同坐标系，且比对时没有提供注释）。默认情况下，一个剪接位点要算"有支持"，需要同时满足：

- 在**同一个文库**里至少有 2 条唯一比对的读段；
- STAR 记录的最大跨剪接伸展至少 12 bp。

`--junctions` 可以重复写，一次传入多个文库。

如果你已经有预先筛好的投影清单，也可以用 `--candidates` 传入，需要包含这些列：`window_id`、`at_gene`、`subgenome`、`seqid`、`start_1based`、`end_1based`、`strand`、`representative_coding_blocks_json`、`supporting_donor_ids`、`support_donors`。

### `pav-audit`：追查"缺失"到底是不是真的缺失

当拷贝数矩阵或泛基因组分析告诉你"这个样本里缺了某个基因"时，`pav-audit` 帮你去基因组和注释里再核实一遍：

1. 取参考基因两侧 1.5 kb、3 kb 和 6 kb 的序列，在目标基因组里定位候选位点；
2. 把参考蛋白投影到目标区间上；
3. 如果提供了同源邻基因表，还能用两侧方向和顺序都一致的一对一锚基因，给没定位上的位点补一次定位。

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

需要本机能运行 minimap2 和 miniprot。

## 输入文件格式

所有表格都是制表符分隔的文本文件（TSV）。FASTA 和 GFF3 都支持普通文本和 `.gz` 压缩。

### 共线性输入（`prepare`）

**`samples.tsv`**

| 列名 | 含义 |
| --- | --- |
| `sample` | 样本名 |
| `role` | 角色：`target_input`（目标）、`donor`（供体）、`outgroup`、`validation_only` |
| `fasta` | 基因组 FASTA 路径 |
| `gff` | 注释 GFF3 路径 |
| `anchor_column` | 该样本在 `anchors.tsv` 里对应的列名 |
| `id_prefix` | 可以留空。填写后，匹配锚点 ID 时会先把 GFF3 基因 ID 开头的这段前缀去掉 |

要点：

- 需要一个 `target_input` 样本，以及若干个 `donor` 样本。
- `outgroup` 和 `validation_only` 的行可以保留下来做记录，不影响运行。
- 相对路径默认从样本表所在的目录算起，也可以用 `--data-root` 另外指定。

**`anchors.tsv`**

包含 `at_gene`、`ancestral_chr`、`ancestral_gene`、`subgenome`，以及每个目标和供体样本各自的 `anchor_column`。

- 同一个祖先区块、同一个亚基因组里的行，请按祖先位点的顺序排好。
- `ancestral_gene` 是空的行会被跳过。
- 某个样本的那一格留空，表示这个样本在这个位置缺少已注释的锚定基因。

### 投影输入（`project`）

直接用 `prepare` 的输出目录就行。如果要自己准备，目录里需要这些内容：

- **`windows.tsv`**：`window_id`、`at_gene`、`subgenome`、`seqid`、`start_1based`、`end_1based`、`kind`。坐标从 1 开始，两端都包含。`kind` 取 `candidate` 或 `positive_control`（旧版的 `control` 也能读）。
- **`regions/<window_id>.fa`**：该区间的一条正向序列，FASTA 标识就是 `window_id`。
- **`queries.tsv`**：`window_id`、`donor`、`query_id`、`query_path`。每个 `query_path` 指向输入目录里的一条蛋白 FASTA，序列标识要和对应的 `query_id` 一致。

### PAV 审核输入（`pav-audit`）

**`cases.tsv`**（必需）

必需列：`case`、`sample`、`family`、`reference_gene`、`reference_protein`、`reference_contig`、`reference_gene_start1`、`reference_gene_end1`、`reference_strand`。

- `case` 在整张表里不能重复。
- `reference_protein` 要和蛋白 FASTA 里的标识一致。
- 坐标从 1 开始，两端都包含。

**`targets.tsv`**（必需）

列：`sample`、`genome_fasta`、`gff`。路径可以相对于样本表。

**`one_to_one_neighbors.tsv`**（可选）

包含 `sample`、`family`，以及 `reference_` 和 `target_` 开头的各一组列：`gene`、`contig`、`start1`、`end1`、`strand`。在每个材料里，基因家族、参考基因、目标基因都必须各自唯一。

**可选的验证用列**

- `cohort` 默认是 `matrix_zero`。做验证时可以设为 `present` 或 `masked`，并用 `expected_gene` 写出预期的注释基因。
- 局部缺失的对照用 `deletion`，同时提供 `prior_deletion_case`、`reference_bracket_start1` 和 `reference_bracket_end1`。

**GFF3 父基因范围的小问题**

有些 GFF3 里，父基因的范围比同一条链上已有转录本还小。加上 `--normalize-parent-bounds` 会生成一份工作副本，把范围修正好，具体改了哪些坐标都记录在 `gff_parent_bounds.tsv` 里。原文件不会被改动。

## 输出文件说明

### `prepare`

- `donor_windows.tsv`：每个窗口对应的供体信息
- 供 `project` 使用的投影输入
- 供体蛋白的来源，以及被筛掉的原因
- `prepare_metadata.json`：输入路径和运行参数

### `project`

- `projection_evidence.tsv`：按窗口汇总的证据，包括供体之间是否一致、可能的移码和终止、比对端点，以及与 GFF3 的重叠情况
- `paf/`：逐个供体的比对结果
- `runs.tsv`：每次比对对应的 PAF 路径
- `run_metadata.json`：软件版本和运行参数

这份报告是用来**筛选和复核**候选位点的。

### `review`

- `locus_review.tsv`：每个位点的复核结论
- `junction_support_by_library.tsv`：每个文库对剪接位点的支持情况
- `proposed_models.gff3`：待审核的编码区模型
- 参数汇总

`proposed_models.gff3` 只收下同时满足以下条件的模型：

- 所有剪接位点都有 RNA-seq 支持；
- 目标组装上的 CDS 能完整翻译；
- 与旧注释没有同链的 CDS 重叠；
- 模型之间没有同链的 CDS 冲突。

几点说明：

- 如果完整的 CDS 需要靠紧挨着的规范终止密码子才完整，报告里会标出这个 3 bp 的延伸。
- 只有一个外显子的位点，以及证据不够的位点，不会进 GFF3，但会保留在 `locus_review.tsv` 里，方便你回头查看。
- 草案里的转录本边界直接采用 CDS 的范围，"全长边界"的状态标为"待核查"。

### `pav-audit`

- `pav_evidence.tsv`：逐位点的分类、编码区投影、与已有注释的重叠，以及尚未确定的原因
- `flank_anchors.tsv`、比对文件、`pav_metadata.json`：定位的依据和运行环境
- `gff_parent_bounds.tsv`：只在使用 `--normalize-parent-bounds` 时生成

**坐标约定：** 目标审核区间用 **0 基半开**坐标；投影出来的 CDS 块用 **1 基闭区间**。两者混着用的时候，请留意一下。

表里的"漏注""编码破坏""局部收缩"都是**待复核**的结果，适合拿去做后续的转录证据验证。

## 常见问题

**我没有 RNA-seq 数据，还能用吗？**
可以。`prepare` 和 `project` 不需要 RNA-seq，你能拿到候选位点和比对证据。RNA-seq 只在 `review` 这一步用。

**重复运行为什么要换输出目录？**
为了避免新旧结果混在一起，导致你分不清哪个文件是哪次跑出来的。

**`review` 为什么要用没提供注释的 STAR 首轮结果？**
我们用 RNA-seq 的剪接支持来复核候选结构。用目标组装构建 STAR 索引并做首轮比对时，都省略已有注释和剪接位点库，避免把待复核的注释用于引导比对。`review` 读取这轮的 `SJ.out.tab`，遇到第 6 列标记为已注释的记录会报错。目标 GFF3 仍通过 `--target-gff` 提供，用于检查候选与已有模型的同链 CDS 重叠。

## 参与和反馈

用得顺手也好，踩了坑也好，都欢迎来告诉我们：

- 遇到问题或有想法，请到 [Issues](https://github.com/nicknameKK/BrassiTrace/issues) 留言。提问时如果能附上你运行的命令、报错信息和 `*_metadata.json`，我们会更快帮你定位。
- 想改进代码或文档，欢迎提交 Pull Request。

<!-- TODO: 如有贡献指南，请在这里补充 CONTRIBUTING.md 的链接 -->

## 引用与许可

<!-- TODO: 如果有论文或预印本，请在这里补充引用方式 -->

<!-- TODO: 请在这里写明开源许可证，并在仓库根目录添加 LICENSE 文件 -->
