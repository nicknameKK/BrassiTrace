# BrassiTrace

BrassiTrace 是面向植物基因组注释精修的命令行工具。`prepare` 利用预先计算的 LF、MF1、MF2 共线性锚点寻找候选区间并提取供体蛋白。`project` 将这些蛋白比对到目标基因组并报告逐位点证据。`review` 核对 RNA-seq 剪接证据并生成待审编码模型。`pav-audit` 对拷贝矩阵或泛基因组分析报出的缺失位点追踪基因组和注释证据。

安装包用户可先读 [QUICKSTART.md](QUICKSTART.md)，其中有离线安装、PowerShell 安装和两个合成示例的命令。查看可用参数可运行 `brassitrace --help` 或 `brassitrace prepare --help`，其他子命令用法相同。

## 安装与运行

需要 Python 3.8 或以上版本和本机可运行的 [miniprot](https://github.com/lh3/miniprot)。试跑使用 miniprot 0.18-r281。

```bash
python -m pip install .
brassitrace prepare \
  --anchors anchors.tsv \
  --samples samples.tsv \
  --output-dir prepared_windows

brassitrace project \
  --input-dir prepared_windows \
  --target-gff target.gff3.gz \
  --output-dir results/projection \
  --threads 4

brassitrace review \
  --projection results/projection/projection_evidence.tsv \
  --genome target.fa.gz \
  --target-gff target.gff3.gz \
  --junctions root=root/SJ.out.tab \
  --junctions shoot=shoot/SJ.out.tab \
  --output-dir results/review
```

`--miniprot` 可指定可执行文件。`--threads` 控制并行的单线程比对数。若有同一组装坐标系的修订注释，可用 `--revised-gff` 生成交叉验证证据。

### 最小端到端示例

安装 BrassiTrace 并将 miniprot、minimap2 加入 PATH 后，从项目根目录运行：

~~~bash
python examples/run_end_to_end_demo.py --output-dir demo_run
~~~

示例生成 20 kb 的合成基因组、启用两个供体的样本表和一个模拟的剪接位点。它依次运行 prepare、project、review 和 pav-audit，验证一个目标窗口、两个供体蛋白、一个 CDS 坐标完全匹配的双外显子 GFF3 草案，以及一个 PAV 原位漏注候选。可以通过 --brassitrace、--miniprot 和 --minimap2 指定可执行文件路径。请为每次运行指定新的输出目录。

如果当前环境只安装了 BrassiTrace，可运行较小的安装检查：

~~~bash
python examples/run_prepare_review_demo.py --output-dir prepare_review_demo_run
~~~

这个示例使用预设的投影和剪接输入，验证候选区间生成及结构复核。

## 共线性输入

- `samples.tsv` 包含 `sample`、`role`、`fasta`、`gff`、`anchor_column` 和 `id_prefix`。需要一个 `target_input` 样本及若干 `donor` 样本。`outgroup` 和 `validation_only` 行可保留供记录。FASTA 和 GFF3 支持普通文本与 `.gz`。相对路径默认从样本表所在目录解析，也可用 `--data-root` 指定。`id_prefix` 可空，填写时用于在匹配锚点 ID 前去掉 GFF3 基因 ID 的对应前缀。
- `anchors.tsv` 包含 `at_gene`、`ancestral_chr`、`ancestral_gene`、`subgenome` 及每个目标和供体的 `anchor_column`。同一祖先区块及亚基因组中的行按祖先位点顺序排列。`ancestral_gene` 空白行跳过。样本列留空表示该样本在此槽位缺少已注释的锚定基因。

`prepare` 默认要求目标缺口两侧各有一个同亚基因组锚点，每侧最多相隔 5 个祖先槽位，目标缺口最长 100,000 bp。至少 2 个供体的对应拷贝需要位于各自的同一对锚点之间。锚定供体数量、可翻译蛋白数量和比对支持供体数量分别记录。默认处理全部候选，试跑可加 `--per-subgenome 10 --controls-per-subgenome 3`。

## 投影输入

可以直接把 `prepare` 的输出目录传给 `project`，也可以提供具备以下结构的目录。

- `windows.tsv` 包含 `window_id`、`at_gene`、`subgenome`、`seqid`、`start_1based`、`end_1based` 和 `kind`。区间坐标从 1 开始，包含两端。`kind` 取 `candidate` 或 `positive_control`，旧版 `control` 也可读取。
- `regions/<window_id>.fa` 包含该区间的一条正向序列，FASTA 标识为 `window_id`。
- `queries.tsv` 包含 `window_id`、`donor`、`query_id` 和 `query_path`。每条 `query_path` 指向输入目录内的一条蛋白 FASTA，序列标识为对应的 `query_id`。

## 输出

`prepare` 输出 `donor_windows.tsv`、投影输入、供体蛋白来源及筛除原因。另附 `prepare_metadata.json` 保存输入路径和参数。

`projection_evidence.tsv` 按窗口输出供体一致性、潜在移码和终止、比对端点及 GFF3 重叠。`paf/` 保存逐供体比对，`runs.tsv` 记录 PAF 路径，`run_metadata.json` 记录版本和参数。报告用于筛选和复核候选位点。

## RNA-seq 复核与编码区草案

`review` 读取与目标 FASTA 同坐标系、未提供注释的 STAR 首轮 `SJ.out.tab`。每个剪接须在同一个文库内有至少 2 条唯一比对读段，并且 STAR 记录的最大跨剪接伸展至少为 12 bp。`--junctions` 可重复输入多个文库。也可用 `--candidates` 接收预筛选的投影清单，其中包括 `window_id`、`at_gene`、`subgenome`、`seqid`、`start_1based`、`end_1based`、`strand`、`representative_coding_blocks_json`、`supporting_donor_ids` 和 `support_donors`。

输出包含 `locus_review.tsv`、`junction_support_by_library.tsv`、`proposed_models.gff3` 和参数汇总。GFF3 只收录全部剪接得到支持、参考序列上的 CDS 可完整翻译、与旧注释无同链 CDS 重叠且相互无同链 CDS 冲突的模型。若完整 CDS 依赖紧邻的规范终止密码子，报告将标记该 3 bp 延伸。单外显子位点和证据不足的位点保留在审核表中。草案的转录本边界采用 CDS 范围，全长边界状态标为待核查。

## PAV 位点审核

`pav-audit` 需要可执行的 minimap2 和 miniprot。它以参考基因两侧 1.5 kb、3 kb 和 6 kb 的序列定位候选位点，再将参考蛋白投影到目标区间。提供同源邻基因表时，可用各侧两个方向与顺序一致的一对一锚基因对未定位位点补定位。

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

- `cases.tsv` 必需列为 `case`、`sample`、`family`、`reference_gene`、`reference_protein`、`reference_contig`、`reference_gene_start1`、`reference_gene_end1`、`reference_strand`。`case` 在表内唯一，`reference_protein` 与蛋白 FASTA 标识一致。输入坐标从 1 开始，包含两端。
- `targets.tsv` 使用 `sample`、`genome_fasta`、`gff`。FASTA 和 GFF3 路径可以相对于样本表，支持普通文本与 `.gz`。
- 可选的 `one_to_one_neighbors.tsv` 含 `sample`、`family`，以及 `reference_` 和 `target_` 各自对应的 `gene`、`contig`、`start1`、`end1`、`strand`。每个材料内的基因家族、参考基因、目标基因各自唯一。
- 可选 `cohort` 默认是 `matrix_zero`。验证时可设为 `present` 或 `masked`，用 `expected_gene` 指定预期注释。局部缺失对照用 `deletion`，并提供 `prior_deletion_case`、`reference_bracket_start1` 和 `reference_bracket_end1`。

`pav_evidence.tsv` 记录逐位点分类、编码投影、已有注释重叠和未决原因。目标审核区间使用 0 基半开坐标，投影 CDS 块使用 1 基闭区间。`flank_anchors.tsv`、比对文件和 `pav_metadata.json` 记录定位依据及运行环境。若源 GFF3 中父基因范围小于同链的已有转录本，可用 `--normalize-parent-bounds` 生成工作副本，坐标调整记录在 `gff_parent_bounds.tsv`。表中的漏注、编码破坏和局部收缩均为待复核结果，可用于后续转录证据验证。
