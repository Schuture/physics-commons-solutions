#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
export TMPDIR="${TMPDIR:-$(pwd)/.tmp}"

DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# data_extracted.json is bundled in $DIR (extracted from arXiv:2312.05129 & 2404.19365 PDFs via extract_data.py)
python3 "$DIR/run_benchmarks.py"
python3 "$DIR/run_convergence.py"
python3 "$DIR/run_mixed_nodes.py"
python3 "$DIR/run_followup.py"
python3 "$DIR/make_figures.py"
