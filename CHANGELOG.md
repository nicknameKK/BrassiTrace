# Changelog

All notable changes to BrassiTrace will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.1.0] - 2026-12-10

### Added
- Bilingual documentation: full English [README.md](README.md) and Chinese manual [README_zh.md](README_zh.md).
- Automated unit test suite under `tests/` covering strand handling, STAR junction validation, coordinate conventions, empty windows, and output directory guards.
- GitHub Actions CI workflow (`.github/workflows/ci.yml`) running unit tests and both synthetic demos across Python 3.8, 3.10, and 3.12.
- Standard open-source release metadata: `CITATION.cff`, `CONTRIBUTING.md`, `CHANGELOG.md`, `.gitignore`, and expanded `pyproject.toml` metadata.

### Changed
- Bumped package version from `0.1.0.dev3` to `0.1.0`.
- Updated `QUICKSTART.md` to reflect MIT licensing and GitHub Releases wheel installation.
- Explicitly specified UTF-8 encoding when reading `proposed_models.gff3` in `examples/run_end_to_end_demo.py`.

### Removed
- Removed tracked release binaries (`wheel/`, `distributions/`) and stale `SHA256SUMS.txt` from the Git tree in favor of GitHub Releases assets.

## [0.1.0.dev3] - 2026-12-10

### Added
- Initial public repository release with MIT License and four core CLI subcommands (`prepare`, `project`, `review`, `pav-audit`).
- Synthetic verification demos (`examples/run_prepare_review_demo.py` and `examples/run_end_to_end_demo.py`).
