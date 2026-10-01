#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PYTHON_BIN="${CELLSAM_PYTHON_BIN:-${PYTHON_BIN:-python}}"

"${PYTHON_BIN}" "${SCRIPT_DIR}/scripts/cellsam_segment_mirrored.py" "$@"
