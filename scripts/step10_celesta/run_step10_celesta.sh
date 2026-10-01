#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
R_SCRIPT_BIN="${R_SCRIPT_BIN:-Rscript}"

"${R_SCRIPT_BIN}" "${SCRIPT_DIR}/run_celesta.R" "$@"
