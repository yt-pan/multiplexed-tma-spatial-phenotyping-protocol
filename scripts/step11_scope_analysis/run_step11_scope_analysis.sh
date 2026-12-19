#!/usr/bin/env bash
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
"${R_SCRIPT_BIN:-Rscript}" "${SCRIPT_DIR}/prepare_scope_input.R" "$@"
