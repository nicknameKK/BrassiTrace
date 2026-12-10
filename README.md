<div align="center">

# BrassiTrace

**A synteny- and local-evidence CLI for auditing plant gene models and apparent gene absences (PAV)**

[![CI](https://github.com/nicknameKK/BrassiTrace/actions/workflows/ci.yml/badge.svg)](https://github.com/nicknameKK/BrassiTrace/actions/workflows/ci.yml)
[![Python](https://img.shields.io/badge/python-3.8%2B%20(stdlib%20only)-3776AB?logo=python&logoColor=white)](https://www.python.org/)
[![Version](https://img.shields.io/badge/version-0.1.0-blue)](https://github.com/nicknameKK/BrassiTrace/releases)
[![License](https://img.shields.io/badge/license-MIT-green)](LICENSE)

**English** | [简体中文](README_zh.md)

[Quick Start](#quick-start) · [Workflow](#workflow) · [Full Usage](#full-usage) · [Interpreting Results](#interpreting-results) · [Changelog](CHANGELOG.md) · [Report Issue](https://github.com/nicknameKK/BrassiTrace/issues)

</div>

---

When a gene is missing from the annotation of a closely related plant genome assembly, is it a **missed annotation**, or has the **underlying sequence at the expected locus changed or been lost**?

**BrassiTrace** anchors expected target intervals using precomputed synteny anchors or reference flanking sequences, audits donor protein projections against existing target annotations, and optionally verifies candidate coding structures with annotation-free RNA-seq splice evidence.

- **Two decoupled workflows**: run the synteny-constrained gene model review pipeline (`prepare` → `project` → `review`), or run locus-level PAV auditing (`pav-audit`) independently.
- **Transparent, review-ready outputs**: emits per-locus localization evidence, donor concordance, splice support, candidate classifications, and draft coding models (GFF3) for human inspection rather than opaque annotation overwrites.
- **Zero third-party Python dependencies**: built purely on the Python 3.8+ standard library, keeping installation fast and conflict-free alongside external aligners (`miniprot`, `minimap2`, optional `STAR`).
- **Benchmarked on *Brassica* and radish genomes**: the gene model workflow was evaluated on Chinese cabbage (*Brassica rapa*) and cabbage (*Brassica oleracea*), and the PAV audit workflow on radish (*Raphanus sativus*).

> [!NOTE]
> BrassiTrace produces per-locus evidence tables, candidate classifications, and review-only coding model drafts (`proposed_models.gff3`) intended for manual curation and downstream verification.

## Table of Contents

- [Workflow](#workflow)
- [Installation](#installation)
- [Quick Start](#quick-start)
- [Runtime and Memory Benchmarks](#runtime-and-memory-benchmarks)
- [Preparing Inputs](#preparing-inputs)
- [Full Usage](#full-usage)
- [Input File Formats](#input-file-formats)
- [Output Files](#output-files)
- [Interpreting Results](#interpreting-results)
- [Scope and Limitations](#scope-and-limitations)
- [Relationship to Other Tools](#relationship-to-other-tools)
- [FAQ](#faq)
- [Citation](#citation)
- [Contributing](#contributing)
- [License](#license)

---

## Workflow

BrassiTrace provides four subcommands organized into two workflows:

- **Gene model review**: run `prepare` → `project` → `review` sequentially (`review` requires first-pass STAR `SJ.out.tab` tables; without RNA-seq, stop after `project` and inspect `projection_evidence.tsv`)
- **Apparent absence (PAV) audit**: run `pav-audit` standalone

```mermaid
flowchart LR
  subgraph G["Gene Model Review Pipeline"]
    direction LR
    A["Synteny anchors<br/>Target and donor assemblies/GFF3"] --> B["prepare<br/>Nominate windows and extract donor proteins"]
    B --> C["project<br/>Project donor proteins and check overlaps"]
    C --> D["review<br/>Verify splices and CDS, export drafts"]
    S["First-pass STAR SJ.out.tab<br/>(required for review)"] --> D
  end

  subgraph P["PAV Audit Pipeline (Standalone)"]
    direction LR
    E["Apparent absence cases<br/>Reference and target data"] --> F["pav-audit<br/>Locate flanks and audit local sequence/annotation"]
  end
```

| Subcommand | Purpose | First files to inspect |
| :--- | :--- | :--- |
| `prepare` | Nominate target windows from LF / MF1 / MF2 subgenome synteny anchors and extract matching-slot donor proteins | `donor_windows.tsv` |
| `project` | Align donor proteins to target windows with `miniprot`; summarize donor concordance and existing annotation overlap | `projection_evidence.tsv` |
| `review` | Verify splice junctions, CDS translation integrity, and same-strand CDS overlap; export passing draft models | `locus_review.tsv`, `proposed_models.gff3` |
| `pav-audit` | Audit reported presence/absence variation (PAV) absences using reference flanks, optional syntenic neighbors, and reference proteins | `pav_evidence.tsv`, `flank_anchors.tsv` |

---

## Installation

### Requirements

| Dependency | Required for | Notes |
| :--- | :---: | :--- |
| **Python 3.8+** | All commands | Pure standard library — no third-party Python dependencies |
| **[miniprot](https://github.com/lh3/miniprot)** | `project`, `pav-audit` | Protein-to-genome alignment; verified with `0.18-r281` |
| **[minimap2](https://github.com/lh3/minimap2)** | `pav-audit` | Reference flank localization; verified with `2.24-r1122` |
| **[STAR](https://github.com/alexdobin/STAR)** | Optional (if `SJ.out.tab` already exists) | Generates the first-pass annotation-free `SJ.out.tab` required by `review`; installing STAR is optional when compliant tables are already prepared |

### Install from source

We recommend installing inside an isolated virtual environment. For offline wheel installation from [GitHub Releases](https://github.com/nicknameKK/BrassiTrace/releases) and Windows PowerShell commands, see [QUICKSTART.md](QUICKSTART.md).

```bash
git clone https://github.com/nicknameKK/BrassiTrace.git
cd BrassiTrace

python -m pip install .

# Verify installation
brassitrace --version
brassitrace --help
brassitrace prepare --help
```

---

## Quick Start

Two self-contained synthetic demo scripts are included under `examples/` (they generate synthetic test data locally without downloading external genomes).

> [!NOTE]
> The release wheel (`brassitrace-0.1.0-py3-none-any.whl`) and `brassitrace-0.1.0.tar.gz` do not include `examples/`. If you installed from a release wheel, also download GitHub's **Source code (zip)** from the [v0.1.0 Release](https://github.com/nicknameKK/BrassiTrace/releases/tag/v0.1.0) or check out tag `v0.1.0` to run the demos below.

### 1. Lightweight demo (Python package only)

Verifies syntenic window nomination (`prepare`) and splice/CDS model review (`review`):

```bash
python examples/run_prepare_review_demo.py --output-dir demo_prepare_review
```

### 2. Full end-to-end demo (requires `miniprot` and `minimap2`)

With `miniprot` and `minimap2` on your `PATH`, run from the repository root:

```bash
python examples/run_end_to_end_demo.py --output-dir demo_full
```

On a synthetic 20 kb target sequence, this script verifies:
1. One candidate window and two donor proteins extracted and projected;
2. One `proposed_models.gff3` draft with two CDS blocks matching exact expected coordinates;
3. One local `annotation_gap_candidate` detected by `pav-audit`.

> [!TIP]
> - If executables are not on `PATH`, pass `--brassitrace`, `--miniprot`, and `--minimap2` explicitly.
> - Always provide a **new output directory** for each run; commands refuse to overwrite existing output directories.

---

## Runtime and Memory Benchmarks

Measured on an LSF cluster (`0.1.0.dev3` validation runs, 8 CPU slots requested per job). Wall-clock time begins after input preparation and excludes job queuing, synteny/orthology inference, and STAR RNA-seq alignment.

| Benchmark job | Scale | Wall time | Max RAM |
| :--- | :--- | ---: | ---: |
| Chiifu window nomination, projection, and review | 856 windows nominated from 3,307 empty slots; 234 windows reviewed (STAR tables precomputed) | 83 s | 475 MB |
| Radish PAV audit | 102 validation cases from RS06 and NJAU_05 (apparent absences and controls) | 64 s | 3,214 MB |

---

## Preparing Inputs

- **Gene model review**: target and donor genome FASTA + GFF3 files, a sample manifest `samples.tsv`, and a precomputed synteny anchor table `anchors.tsv`. To export RNA-seq-verified GFF3 drafts, also supply first-pass annotation-free STAR splice junction tables (`SJ.out.tab`) mapped to the target assembly.
- **PAV audit**: a focal case table `cases.tsv`, a target sample manifest `targets.tsv`, the reference genome FASTA, and reference donor protein FASTA. A one-to-one conserved neighbor table `one_to_one_neighbors.tsv` is optional.

See [Input File Formats](#input-file-formats) for exact column specifications.

<details>
<summary><b>Expand: Generating annotation-free first-pass <code>SJ.out.tab</code> with STAR</b></summary>

Build the STAR index from the exact same assembly used for the target GFF3. Omit any existing GTF/GFF annotation and splice junction database during indexing and alignment so that splice junctions are discovered strictly from RNA-seq reads. Example for paired-end RNA-seq (adjust intron bounds to your species; see the [STAR manual](https://github.com/alexdobin/STAR/blob/master/doc/STARmanual.pdf)):

```bash
mkdir -p star_index root

# 1. Build annotation-free genome index (use uncompressed target.fa)
STAR --runMode genomeGenerate --runThreadN 8 \
  --genomeDir star_index --genomeFastaFiles target.fa

# 2. First-pass alignment to produce SJ.out.tab
STAR --runThreadN 8 --genomeDir star_index --twopassMode None \
  --readFilesIn root_R1.fq.gz root_R2.fq.gz --readFilesCommand zcat \
  --outFilterMultimapNmax 1 \
  --alignIntronMin 20 --alignIntronMax 100000 --alignSJoverhangMin 12 \
  --outSAMtype None --outFileNamePrefix root/
```

Pass the resulting file to `review` via `--junctions root=root/SJ.out.tab`. BrassiTrace validates that column 6 (annotated junction flag) equals `0` for every row.

</details>

---

## Full Usage

### Gene model review

```bash
# Step 1: Nominate syntenic windows and extract donor proteins
brassitrace prepare \
  --anchors anchors.tsv \
  --samples samples.tsv \
  --output-dir prepared_windows

# Step 2: Project donor proteins and summarize annotation overlaps
brassitrace project \
  --input-dir prepared_windows \
  --target-gff target.gff3.gz \
  --output-dir results/projection \
  --threads 4

# Step 3: Audit splice junctions and CDS integrity, export draft GFF3
brassitrace review \
  --projection results/projection/projection_evidence.tsv \
  --genome target.fa.gz \
  --target-gff target.gff3.gz \
  --junctions root=root/SJ.out.tab \
  --junctions shoot=shoot/SJ.out.tab \
  --output-dir results/review
```

**Key options**
- **`prepare`**: requires one same-subgenome anchor on each side within at most 5 ancestral slots, a maximum window length of `100,000 bp`, and at least 2 syntenic donor genomes by default. For quick pilot runs, add `--per-subgenome 10 --controls-per-subgenome 3` to subsample candidates and positive controls.
- **`project`**: `--threads` sets the number of concurrent single-thread `miniprot` jobs; use `--miniprot` to point to a custom binary. If a revised annotation exists on the same coordinate system, pass `--revised-gff` to record projection overlaps against it.
- **`review`**: evaluates exact strand-specific intron coordinates, requiring at least **2 uniquely mapped reads** and **12 bp maximum overhang** within the same library per junction by default. `--junctions` may be repeated for multiple libraries, and different introns of one candidate may be supported by different libraries. You can also pass a custom filtered shortlist via `--candidates`.

---

### Apparent absence (PAV) audit

`pav-audit` maps reference flanks of **1.5 kb, 3 kb, and 6 kb** on both sides of each focal gene to the target assembly with `minimap2`, then aligns the reference protein across the located interval with `miniprot`.

When flank localization is unresolved, optional one-to-one conserved neighbors (`--neighbors`) provide fallback localization, requiring at least two neighbors per side on the same target contig with preserved order and relative orientation.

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

**Key options**
- `--neighbors` is optional; omit it to rely solely on flanking sequences.
- `--threads` sets the `minimap2` thread count per target assembly.
- Add `--normalize-parent-bounds` to generate analysis-only GFF3 copies when parent `gene` spans need to be expanded to cover compatible same-strand child transcripts.

---

## Input File Formats

All tabular inputs are **TSV (tab-separated)**. FASTA and GFF3 files accept plain text or `.gz`. Sequence IDs and coordinate systems must match across target FASTA, GFF3, and STAR junction tables.

<details>
<summary><b>Synteny inputs (<code>prepare</code>)</b></summary>

| File | Required / key columns |
| :--- | :--- |
| `samples.tsv` | `sample`, `role`, `fasta`, `gff`, `anchor_column`, and optional `id_prefix` |
| `anchors.tsv` | `at_gene`, `ancestral_chr`, `ancestral_gene`, `subgenome`, plus one column per sample referenced by `anchor_column` |

- `samples.tsv` requires one `target_input` row and `donor` rows; `outgroup` and `validation_only` rows may be recorded for provenance. `id_prefix` strips a leading prefix from GFF3 gene IDs when matching. Relative paths resolve from the manifest directory unless `--data-root` is provided.
- Rows within each ancestral block and subgenome in `anchors.tsv` must be ordered by ancestral locus. Rows with an empty `ancestral_gene` are skipped; empty cells indicate no annotated anchor gene for that sample at that slot.

</details>

<details>
<summary><b>Projection and candidate inputs (<code>project</code>, <code>review</code>)</b></summary>

`project` directly consumes the output directory of `prepare`. If constructing a custom input directory manually, supply:

- **`windows.tsv`**: `window_id`, `at_gene`, `subgenome`, `seqid`, `start_1based`, `end_1based`, `kind` (**1-based inclusive** coordinates; `kind` is `candidate` or `positive_control`, with legacy `control` supported).
- **`regions/<window_id>.fa`**: forward-strand FASTA sequence for each window whose record ID matches `window_id`.
- **`queries.tsv`**: `window_id`, `donor`, `query_id`, `query_path` pointing to single-record protein FASTA files inside the input directory whose record ID matches `query_id`.

When passing a custom shortlist to `review --candidates`, required columns are: `window_id`, `at_gene`, `subgenome`, `seqid`, `start_1based`, `end_1based`, `strand`, `representative_coding_blocks_json`, `supporting_donor_ids`, `support_donors`.

</details>

<details>
<summary><b>PAV audit inputs (<code>pav-audit</code>)</b></summary>

| File | Required / key columns |
| :--- | :--- |
| `cases.tsv` | `case`, `sample`, `family`, `reference_gene`, `reference_protein`, `reference_contig`, `reference_gene_start1`, `reference_gene_end1`, `reference_strand` |
| `targets.tsv` | `sample`, `genome_fasta`, `gff` (relative paths resolve from this file's directory) |
| `one_to_one_neighbors.tsv` (optional) | `sample`, `family`, plus `reference_` and `target_` prefixed `gene`, `contig`, `start1`, `end1`, `strand` columns |

- `case` must be unique across `cases.tsv`, `reference_protein` must match a sequence ID in the donor protein FASTA, and reference coordinates are **1-based inclusive**. In `one_to_one_neighbors.tsv`, gene family, reference gene, and target gene must each be unique per sample.
- `cohort` defaults to `matrix_zero`. Present or masked annotation controls use `present` or `masked` together with `expected_gene`. Local deletion controls with prior breakpoint evidence use `deletion` with `prior_deletion_case`, `reference_bracket_start1`, and `reference_bracket_end1`.

</details>

---

## Output Files

| Subcommand | Files | Contents |
| :--- | :--- | :--- |
| **`prepare`** | `donor_windows.tsv`, `windows.tsv`, `queries.tsv` | Nominated windows, syntenic donors, and projection manifests |
| | `query_sources.tsv`, `rejections.tsv` | Donor protein provenance and exclusion reasons |
| | `prepare_metadata.json` | Input paths and nomination parameters |
| **`project`** | `projection_evidence.tsv` | Per-window protein projections, donor concordance, frameshift/stop flags, and annotation overlaps |
| | `paf/`, `runs.tsv`, `run_metadata.json` | Per-donor alignments, run manifest, and aligner settings |
| **`review`** | `locus_review.tsv`, `junction_support_by_library.tsv` | Per-locus review decisions and per-library splice support |
| | `proposed_models.gff3`, `summary.json` | Passing review-only coding model drafts and run summary |
| **`pav-audit`** | `pav_evidence.tsv`, `flank_anchors.tsv`, `pav_metadata.json` | Per-case classifications, localization/projection evidence, and run parameters |
| | `gff_parent_bounds.tsv` | GFF3 parent-span normalization log (header only if no adjustments were needed) |

> [!IMPORTANT]
> **Coordinate conventions**: in `pav_evidence.tsv`, target bracket intervals (`target_start0`, `target_end0`) use **0-based half-open** coordinates, whereas projected CDS blocks (`projected_cds_blocks_1based`) use **1-based inclusive** coordinates.

---

## Interpreting Results

### Candidate coding models (`review`)

`proposed_models.gff3` includes only multi-exon candidates that pass all checks:
1. Every predicted intron has qualifying RNA-seq splice support;
2. The CDS translates to an intact ORF;
3. Both the candidate and its donor-supported coding blocks pass same-strand existing-CDS overlap checks, and exported drafts have no same-strand CDS conflicts with one another.

- Some drafts extend 3 bp along the transcription direction to capture an adjacent stop codon (`cds_status = included_adjacent_stop` in `locus_review.tsv`).
- Single-exon loci, candidates with incomplete splice support, and conflicting proposals are all recorded in `locus_review.tsv` with explicit `decision` values.
- Exported transcript spans correspond to CDS boundaries only (`transcript_bounds=cds_extent_only`); full-length UTR boundaries require independent verification.

### Apparent gene absences (`pav-audit`)

Start with `classification` and `locator` in `pav_evidence.tsv`, then inspect `flank_anchors.tsv` for flank or neighbor localization evidence.

| Key classification | Interpretation and next step |
| :--- | :--- |
| `annotation_gap_candidate` | Complete, high-threshold coding projection at the expected locus with no corresponding same-strand model in the target annotation |
| `overlapping_existing_annotation` | Projection overlaps existing same-strand CDS; check gene ID mapping and gene-family clustering used to build the PAV matrix |
| `coding_disruption_candidate` | Qualifying local alignment reports frameshifts or internal stop codons; inspect target sequence variation or assembly quality |
| `local_contraction_candidate` | Flank-anchored target interval is strongly contracted; inspect candidate deletion breakpoints |
| `local_deletion_with_prior_junction_support` | Contracted target interval with prior breakpoint evidence supplied in the control manifest |
| Unresolved / other review classes | Insufficient anchors, inconsistent neighbor synteny, bracket geometry issues, missing qualifying local alignment, or incomplete projection |

> [!NOTE]
> When comparing against whole-genome homology searches or annotation liftover results, first confirm whether a hit falls **within the expected syntenic interval** before using it to explain a PAV absence; hits elsewhere only indicate homologous sequence elsewhere in the assembly.

---

## Scope and Limitations

- **Requires precomputed synteny anchors**: `prepare` reads existing LF / MF1 / MF2 subgenome labels and anchor tables. Current benchmarks cover *Brassica rapa*, *Brassica oleracea*, and *Raphanus sativus*; verify anchor compatibility before applying to other clades.
- **Window constraints trade recall for specificity**: restricting searches to syntenic intervals reduces misassignment to ancient paralogs, but rearranged loci or wide gaps may be skipped.
- **Splice detection depends on RNA-seq sampling**: absence of splice support should be interpreted in light of sampled tissues, developmental stages, and sequencing depth; supported drafts still need full-length transcript review.
- **PAV calls depend on local sequence quality**: flank uniqueness, local assembly contiguity, and donor protein quality all affect classification; unlocalized or weak-evidence cases remain flagged for review.

---

## Relationship to Other Tools

| Tool | Role and relationship to BrassiTrace |
| :--- | :--- |
| **[Liftoff](https://github.com/agshumate/Liftoff)** | Annotation transfer between assemblies. In our transfer benchmarks, Liftoff recovered more expected loci overall; BrassiTrace complements it by auditing uncalled or questionable loci with explicit local evidence. |
| **[SynGAP](https://github.com/yanyew/SynGAP)** | Synteny-guided recovery of missed genes and structural revision. BrassiTrace focuses on synteny-anchored localization, auditable per-locus evidence tables, and manual curation workflows. |
| **[GET_PANGENES](https://github.com/Ensembl/plant-scripts/tree/master/pangenes)** | Whole-genome alignment pan-gene construction and occupancy matrices. Apparent absences from pan-gene matrices can be formatted as `cases.tsv` and audited with `pav-audit`. |

---

## FAQ

<details>
<summary><b>Where can I start if I do not have RNA-seq data?</b></summary>

Run `prepare` and `project`, then inspect `projection_evidence.tsv` for donor protein support and existing annotation overlaps. You can also run `pav-audit` standalone whenever reference flanks and donor proteins are available.

</details>

<details>
<summary><b>Why does <code>review</code> require first-pass, annotation-free STAR <code>SJ.out.tab</code> files?</b></summary>

To audit candidate gene structures independently using raw RNA-seq reads without letting the existing annotation bias junction alignment. `review --target-gff` is used strictly during conflict checking for same-strand CDS overlap.

</details>

<details>
<summary><b>Why do commands require a fresh output directory on every run?</b></summary>

Each subcommand writes atomically into a new directory to prevent accidental clobbering and keep analyses reproducible. Outputs from earlier steps can be reused directly as inputs to downstream steps.

</details>

<details>
<summary><b>Why were some reviewed candidates excluded from <code>proposed_models.gff3</code>?</b></summary>

Inspect `decision`, `junction_status`, and `cds_status` in `locus_review.tsv` to distinguish incomplete splice support, single-exon loci, ORF issues, and same-strand CDS overlaps.

</details>

---

## Citation

If you use BrassiTrace in your research, please cite this repository using GitHub's **"Cite this repository"** button (powered by [CITATION.cff](CITATION.cff)) and include the software version (`0.1.0`). Formal manuscript citation details and a Zenodo archive DOI will be added upon publication.

---

## Contributing

Bug reports, feature suggestions, and pull requests are welcome! Please see [CONTRIBUTING.md](CONTRIBUTING.md) for guidelines on running tests and submitting changes, or open an issue on [GitHub Issues](https://github.com/nicknameKK/BrassiTrace/issues).

---

## License

BrassiTrace is released under the [MIT License](LICENSE).
