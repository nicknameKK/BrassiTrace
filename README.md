# BrassiTrace

![Python](https://img.shields.io/badge/python-3.8%2B-blue)

**基于共线性的植物基因组注释复核工具，用于检查候选基因模型和表观基因缺失。**

BrassiTrace 利用已有的共线性锚点确定基因的预期位置，在目标区间内投影供体蛋白，并用 RNA-seq 剪接证据复核候选编码序列（CDS）。对于拷贝数或存在／缺失变异（PAV）矩阵中的表观缺失，它逐位点核查基因组序列、已有注释和定位证据。

当前开发版为 `0.1.0.dev3`。基因模型复核在白菜（*Brassica rapa*）和甘蓝（*Brassica oleracea*）上评测，表观缺失复核在萝卜（*Raphanus sativus*）上评测。输出的候选 GFF3 和 PAV 分类供人工复核。

## 工作流程

| 子命令 | 用途 | 首先查看的输出 |
| --- | --- | --- |
| `prepare` | 根据预先提供的 LF、MF1、MF2 共线性锚点定位候选窗口并提取供体蛋白 | `donor_windows.tsv`、`windows.tsv`、`queries.tsv` |
| `project` | 在目标窗口内用 miniprot 投影供体蛋白，汇总供体一致性和已有注释重叠 | `projection_evidence.tsv` |
| `review` | 核查剪接位点、CDS 完整性和同链重叠，导出通过规则的编码模型草案 | `locus_review.tsv`、`junction_support_by_library.tsv`、`proposed_models.gff3` |
| `pav-audit` | 使用参考侧翼和蛋白证据复核已列出的表观缺失位点，可用共线性邻基因补充定位 | `pav_evidence.tsv`、`flank_anchors.tsv` |

基因模型复核依次运行 `prepare`、`project` 和 `review`。没有 RNA-seq 时，可在 `project` 后查看蛋白投影证据。`pav-audit` 可独立运行。

## 安装

需要 Python 3.8 或以上。`project` 和 `pav-audit` 需要 [miniprot](https://github.com/lh3/miniprot)，`pav-audit` 还需要 [minimap2](https://github.com/lh3/minimap2)。合成端到端示例的验证环境见 [QUICKSTART.md](QUICKSTART.md)，其中也有 wheel 离线安装和 Windows PowerShell 命令。

在源码目录运行以下命令。

```bash
python -m pip install .
brassitrace --version
brassitrace --help
brassitrace prepare --help
```

## 快速上手

安装后，在仓库根目录运行轻量示例。它用合成样本验证窗口生成和候选结构复核，所需的比对和剪接输入由示例提供。

```bash
python examples/run_prepare_review_demo.py --output-dir demo_prepare_review
```

确认 miniprot 和 minimap2 都在 `PATH` 中后，可运行四个子命令的端到端示例。

```bash
python examples/run_end_to_end_demo.py --output-dir demo_full
```

预期输出为一个候选窗口、两个供体蛋白、一份含两个 CDS 块的 GFF3 草案，以及一个 `annotation_gap_candidate`。两套示例都在本地生成合成输入。每次运行请指定一个新输出目录。端到端示例可用 `--brassitrace`、`--miniprot` 和 `--minimap2` 指定可执行文件路径。

## 用自己的数据运行

### 基因模型复核

准备目标和供体的基因组 FASTA、GFF3、样本表及按祖先位点排序的共线性锚点表。`prepare` 默认要求目标两侧都有同亚基因组的锚点，每侧至多相隔 5 个祖先槽位，窗口至多为 100,000 bp，并得到至少两个共线性供体的支持。可以用 `--per-subgenome 10 --controls-per-subgenome 3` 先试跑少量候选和阳性对照。

```bash
brassitrace prepare \
  --anchors anchors.tsv --samples samples.tsv \
  --output-dir prepared_windows

brassitrace project \
  --input-dir prepared_windows --target-gff target.gff3.gz \
  --output-dir results/projection --threads 4

brassitrace review \
  --projection results/projection/projection_evidence.tsv \
  --genome target.fa.gz --target-gff target.gff3.gz \
  --junctions root=root/SJ.out.tab --junctions shoot=shoot/SJ.out.tab \
  --output-dir results/review
```

`project --threads` 控制同时运行的单线程比对任务数。若有基于同一目标组装的修订版 GFF3，可在 `project` 阶段加 `--revised-gff`，在证据表中记录与修订注释的重叠。

### 表观缺失复核

`pav-audit` 从参考位点两侧提取 1.5、3 和 6 kb 的序列，用 minimap2 在目标组装中定位，再用 miniprot 核查目标区间的局部编码证据。提供 `--neighbors` 时，可用一对一同源邻基因补充定位。

```bash
brassitrace pav-audit \
  --cases cases.tsv --samples targets.tsv \
  --reference reference.fa.gz --donors reference_proteins.faa.gz \
  --neighbors one_to_one_neighbors.tsv \
  --output-dir results/pav_audit --threads 8
```

`--neighbors` 可省略。这里的 `--threads` 控制每个目标的 minimap2 线程数。如需调整分析副本中的 GFF3 父基因范围，可用 `--normalize-parent-bounds`，并在 `gff_parent_bounds.tsv` 中查看调整记录。

## 输入格式

表格使用制表符分隔（TSV）。基因组 FASTA 和 GFF3 支持普通文本和 `.gz` 文件。目标 FASTA、GFF3 和 STAR 剪接表应来自同一组装坐标系，并使用一致的序列名。合成示例会生成可直接查看的输入模板。

### 共线性锚点和投影

| 输入 | 必需信息 |
| --- | --- |
| `samples.tsv` | `sample`、`role`、`fasta`、`gff`、`anchor_column`。可选 `id_prefix` 用于在匹配时去掉 GFF3 基因 ID 的前缀。 |
| `anchors.tsv` | `at_gene`、`ancestral_chr`、`ancestral_gene`、`subgenome`，以及目标和供体样本各自的 `anchor_column`。同一祖先区块和亚基因组内按祖先位点排序。 |
| `windows.tsv` | `window_id`、`at_gene`、`subgenome`、`seqid`、`start_1based`、`end_1based`、`kind`。坐标为 1 基闭区间，`kind` 使用 `candidate` 或 `positive_control`。 |
| `queries.tsv` | `window_id`、`donor`、`query_id`、`query_path`。每个路径指向一条蛋白 FASTA，序列 ID 与 `query_id` 一致。 |

样本表使用一个 `target_input` 和若干 `donor`。`outgroup` 和 `validation_only` 行可用于记录样本。相对路径默认从样本表所在目录解析，也可通过 `--data-root` 指定基准目录。锚点表中的空样本单元格表示该样本在该祖先位点缺少已注释锚基因，`ancestral_gene` 为空的行会跳过。

可以直接把 `prepare` 的输出传给 `project`。若自行准备投影输入，除了 `windows.tsv` 和 `queries.tsv`，还需提供各窗口的正向序列 `regions/<window_id>.fa`，FASTA 序列 ID 使用 `window_id`。

`review` 也接受通过 `--candidates` 指定的候选表，需包含 `window_id`、`at_gene`、`subgenome`、`seqid`、`start_1based`、`end_1based`、`strand`、`representative_coding_blocks_json`、`supporting_donor_ids` 和 `support_donors`。

### PAV 审核

| 输入 | 必需信息 |
| --- | --- |
| `cases.tsv` | `case`、`sample`、`family`、`reference_gene`、`reference_protein`、`reference_contig`、`reference_gene_start1`、`reference_gene_end1`、`reference_strand`。`case` 全表唯一，参考坐标使用 1 基闭区间，蛋白 ID 与 FASTA 一致。 |
| `targets.tsv` | `sample`、`genome_fasta`、`gff`。相对路径以此表所在目录为基准。 |
| `one_to_one_neighbors.tsv`（可选） | `sample`、`family`，以及带 `reference_` 和 `target_` 前缀的两组字段 `gene`、`contig`、`start1`、`end1`、`strand`。每个样本内的家族、参考基因和目标基因各自唯一。 |

`cohort` 默认是 `matrix_zero`。阳性及遮蔽对照可分别使用 `present` 和 `masked`，并用 `expected_gene` 指定预期注释。已有断点证据的局部缺失对照使用 `deletion`，并填写 `prior_deletion_case`、`reference_bracket_start1` 和 `reference_bracket_end1`。

## 如何解读输出

### RNA-seq 剪接证据与 GFF3 草案

`review` 读取目标组装上未引入现有注释或已知剪接位点的 STAR 首轮 `SJ.out.tab`。这样可避免待复核的注释直接引导剪接比对。BrassiTrace 要求表中第 6 列（是否为已注释剪接位点）为 `0`。`--target-gff` 用于随后检查候选与现有模型的同链 CDS 重叠。

剪接位点须与预期坐标及链向吻合。默认每个位点要在至少一个文库中同时达到 **2 条唯一比对读段**和 **12 bp 的最大跨剪接伸展（maximum overhang）**。同一候选的不同剪接位点可以由不同文库支持。

`proposed_models.gff3` 收录所有剪接位点均有支持、CDS 可完整翻译、与旧注释及其他待导出候选均无同链 CDS 冲突的多外显子模型。部分模型可用相邻的终止密码子补齐末端 3 bp，具体记录见 `locus_review.tsv`。单外显子模型、证据不足和存在冲突的候选保留在复核表中。草案的转录本边界沿用 CDS 范围，全长边界仍待独立核查。

`prepare_metadata.json`、`run_metadata.json` 和 `summary.json` 分别记录制备、投影和结构复核的参数或输入。投影的逐供体比对见 `paf/`，运行清单见 `runs.tsv`。

### 表观缺失证据

`pav_evidence.tsv` 记录预期位点定位、局部蛋白投影、已有注释重叠和未能判定的原因。结合 `flank_anchors.tsv` 查看侧翼定位依据，结合 `pav_metadata.json` 核对运行参数。目标审核区间使用 **0 基半开**坐标，投影 CDS 块使用 **1 基闭区间**。

漏注、编码区破坏及局部收缩均是待复核的候选解释。锚点不足、位点无法定位或缺少局部投影时，应结合逐位点证据判断矩阵中的表观缺失。

## 反馈、引用与许可

使用问题可在 [Issues](https://github.com/nicknameKK/BrassiTrace/issues) 中提交。请附 BrassiTrace 版本、相关命令和报错信息。

<!-- TODO: 补充贡献指南。 -->
<!-- TODO: 补充论文或预印本引用。 -->
<!-- TODO: 确认著作权人与开源许可后添加 LICENSE，并在此链接。 -->

论文引用与开源许可待确认。
