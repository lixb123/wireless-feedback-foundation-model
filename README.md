# Wireless Feedback Foundation Model

This public repository contains the reproducibility code, deployed C sources, model parameters, anonymized derived features, and audit tables for the wireless edge feedback study. The manuscript and its PDF/TeX sources are intentionally excluded.

## Contents

- code/host/ contains feature construction, cross-code scoring, calibration, timing prediction, and paired-analysis code.
- code/firmware/ contains the C sources and generated headers used by the edge and terminal builds.
- models/ contains the compact model parameters used by the scoring path.
- data/features/ contains derived 80-dimensional feature arrays.
- data/results/ contains anonymized audit and calibration tables.
- scripts/summarize_results.py prints the main per-mode totals.

## Reproduction

Use Python 3.11 or newer with NumPy, pandas, SciPy, and scikit-learn. From the repository root run:

~~~text
python scripts/summarize_results.py
~~~

The firmware sources require the ESP-IDF toolchain and the board-specific linker setup. Board flashing scripts, serial identifiers, flash snapshots, and compiled binaries are intentionally omitted.

## Data handling

The published records are derived from the measured and replayed experiments. Raw IQ recordings are not included in this repository. The JSON metadata was sanitized to remove MAC addresses, sequence identifiers, local paths, aligned hashes, and serial details.

No manuscript, author-information file, or submission package is included.

## Licenses

Code in `code/` and `scripts/` is licensed under MIT. The derived data in `data/` and model parameter files in `models/` are licensed under CC BY 4.0. See `LICENSE`, `LICENSE-DATA`, and `LICENSE-MAP.md`.
