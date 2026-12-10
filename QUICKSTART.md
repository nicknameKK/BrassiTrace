# BrassiTrace 0.1.0 Quick Start

BrassiTrace has two workflows. Use `prepare`, `project`, and `review` to nominate and review candidate gene models. Use `pav-audit` to investigate specific reported gene absences against the target assembly and annotation. BrassiTrace requires Python 3.8 or later (standard library only). `project` uses `miniprot`; `pav-audit` uses `miniprot` and `minimap2`. The verified end-to-end example used `miniprot` 0.18-r281 and `minimap2` 2.24-r1122.

For full documentation of input columns, evidence thresholds, and output fields, see [README.md](README.md) (English) or [README_zh.md](README_zh.md) (简体中文).

## Install from a release wheel (offline-friendly)

Download `brassitrace-0.1.0-py3-none-any.whl` (and optionally `SHA256SUMS.txt` for checksum verification) from [GitHub Releases](https://github.com/nicknameKK/BrassiTrace/releases/tag/v0.1.0), then run the following commands. The wheel can be installed with network access disabled because BrassiTrace has no third-party Python dependencies.

Linux, macOS, or WSL shell:

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install --no-index --no-deps brassitrace-0.1.0-py3-none-any.whl
brassitrace --version
brassitrace --help
```

Windows PowerShell:

```powershell
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install --no-index --no-deps .\brassitrace-0.1.0-py3-none-any.whl
.\.venv\Scripts\brassitrace.exe --version
.\.venv\Scripts\brassitrace.exe --help
```

The expected version is `BrassiTrace 0.1.0`. Each subcommand also has its own help, for example `brassitrace prepare --help`. A source checkout can be installed with `python -m pip install .` in a Python environment with build dependencies available.

## Run a synthetic example

> **Note:** Neither `brassitrace-0.1.0-py3-none-any.whl` nor `brassitrace-0.1.0.tar.gz` includes the `examples/` directory. To run the synthetic demos after installing from a release wheel, also download GitHub's auto-generated **Source code (zip)** from the [v0.1.0 Release page](https://github.com/nicknameKK/BrassiTrace/releases/tag/v0.1.0) and unpack it, or check out the `v0.1.0` tag (`git clone --branch v0.1.0 https://github.com/nicknameKK/BrassiTrace.git`), then run the commands below from that directory.

For a check that needs only the installed Python package, run:

```bash
python examples/run_prepare_review_demo.py --output-dir demo_prepare_review
```

In PowerShell without activation, use the virtual environment paths:

```powershell
.\.venv\Scripts\python.exe .\examples\run_prepare_review_demo.py --brassitrace (Resolve-Path -LiteralPath '.\.venv\Scripts\brassitrace.exe').Path --output-dir demo_prepare_review
```

A passing run reports one candidate window, two donor proteins, and a draft with two CDS blocks and one supported intron. The output directory includes the generated `samples.tsv`, `anchors.tsv`, FASTA, GFF3, and splice input for inspection.

For the full test, add `miniprot` and `minimap2` to `PATH` and run:

```bash
python examples/run_end_to_end_demo.py --output-dir demo_full
```

The full example also verifies real protein projection and one `annotation_gap_candidate` in `demo_full/pav/pav_evidence.tsv`. Use `--miniprot`, `--minimap2`, and `--brassitrace` on that example to supply executable paths explicitly. Use a new output directory for each run. Both examples generate synthetic inputs locally.

## Gene model review with your data

Prepare target and donor assembly FASTA files and their annotations. Build `samples.tsv` with one `target_input` row and donor rows. Prepare an ordered `anchors.tsv` from existing synteny and LF/MF1/MF2 assignments. Each sample's `anchor_column` must exist in the anchor table. The demo files show the expected form.

```bash
brassitrace prepare --anchors anchors.tsv --samples samples.tsv --output-dir prepared
brassitrace project --input-dir prepared --target-gff target.gff3 --output-dir projected --threads 4
```

Inspect `prepared/donor_windows.tsv` and `projected/projection_evidence.tsv`. To review coding models with RNA-seq evidence, use first-pass STAR `SJ.out.tab` tables from the target assembly. Each `--junctions` argument takes a library name and a file separated by `=`. For example:

```bash
brassitrace review --projection projected/projection_evidence.tsv --genome target.fa --target-gff target.gff3 --junctions root=root/SJ.out.tab --output-dir reviewed
```

Open `reviewed/locus_review.tsv` for decisions and `reviewed/junction_support_by_library.tsv` for individual junctions. `reviewed/proposed_models.gff3` contains candidate coding models that met the review criteria. Transcript boundaries in those drafts follow the CDS and require independent review. With protein evidence alone, use `projection_evidence.tsv` as the output for candidate review.

## PAV audit with your data

Prepare a case list containing the expected reference position and donor protein ID for each case, a target sample manifest, the reference assembly, and donor proteins. See `pav_case.tsv` and `pav_targets.tsv` in the full demo for the required columns. For example:

```bash
brassitrace pav-audit --cases cases.tsv --samples targets.tsv --reference reference.fa --donors reference_proteins.faa --output-dir pav_audit --threads 8
```

If you have one-to-one syntenic neighbor pairs, add `--neighbors one_to_one_neighbors.tsv`. Read `pav_audit/pav_evidence.tsv` together with `flank_anchors.tsv` to examine localization and coding evidence for each case. Use the reported candidate categories as evidence for follow-up review.

## Diagnose common setup problems

- Use a new output directory when rerunning a command. Input manifests and existing outputs can be reused as inputs to subsequent commands.
- Keep the FASTA sequence names, GFF3 sequence names, and STAR sequence names consistent for the target assembly. Relative paths inside a sample manifest resolve from the manifest directory. `prepare` also accepts `--data-root`.
- The default nomination requires two supporting donor genomes. Check the donor roles, anchor columns, and donor gene IDs if the `prepare` output is empty.
- If an aligner is outside `PATH`, give its full path with `--miniprot` or `--minimap2` on the applicable command. Check each command's `--help` for its options.

BrassiTrace is released under the MIT License; see [LICENSE](LICENSE) for details.
