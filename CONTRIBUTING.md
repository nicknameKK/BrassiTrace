# Contributing to BrassiTrace

Thank you for your interest in contributing to BrassiTrace!

## Reporting Issues

When opening an issue on [GitHub Issues](https://github.com/nicknameKK/BrassiTrace/issues), please include:

- The output of `brassitrace --version` and your Python / aligner versions (`miniprot`, `minimap2`, `STAR` if applicable).
- The exact command line you ran and the full error message or unexpected output.
- A minimal snippet of the input tables or a small reproducible example when possible.

## Development Setup

BrassiTrace intentionally depends only on the **Python 3.8+ standard library** for its Python package. Please avoid introducing third-party Python runtime dependencies unless discussed in an issue first.

```bash
git clone https://github.com/nicknameKK/BrassiTrace.git
cd BrassiTrace
python -m venv .venv
source .venv/bin/activate   # Windows PowerShell: .\.venv\Scripts\Activate.ps1
python -m pip install -e .
```

## Running Tests

Run the unit test suite (requires only Python 3.8+):

```bash
python -m unittest discover -s tests -v
```

Run the lightweight synthetic demo:

```bash
python examples/run_prepare_review_demo.py --output-dir demo_prepare_review
```

If `miniprot` and `minimap2` are on your `PATH`, also run the end-to-end demo:

```bash
python examples/run_end_to_end_demo.py --output-dir demo_full
```

## Submitting Pull Requests

1. Fork the repository and create a focused feature or fix branch from `main`.
2. Add or update unit tests in `tests/` for any bug fix or behavioral change.
3. Update `README.md` / `README_zh.md` if CLI flags, input schemas, or outputs change.
4. Ensure all unit tests and demos pass cleanly before opening your pull request.
