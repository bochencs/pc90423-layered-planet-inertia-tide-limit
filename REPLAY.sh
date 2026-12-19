#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export CXX="${CXX:-c++}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
unset PYTHONOPTIMIZE
export PYTHONDONTWRITEBYTECODE=1
python3 barrier.py
python3 scalar.py
python3 audit_core.py
echo "REPLAY FINISHED"
