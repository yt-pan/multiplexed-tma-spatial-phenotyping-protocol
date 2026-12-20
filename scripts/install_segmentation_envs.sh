#!/usr/bin/env bash
set -euo pipefail

usage() {
    cat <<'EOF'
Usage: scripts/install_segmentation_envs.sh [options]

Options:
  --methods LIST              Comma-separated method IDs or all
  --env-root PATH             Environment root
  --manager NAME              auto, mamba or venv (default: auto)
  --python310 PATH            Python 3.10 executable for venvs
  --mediar-source PATH        Existing MEDIAR git checkout
  --mediar-commit SHA         Expected MEDIAR source commit
  --cellotype-python PATH     Python 3.8 executable for CelloType downloader
  --download-cellotype        Download selected CelloType checkpoints
  --cellotype-files LIST      Comma-separated CelloType checkpoint filenames
  -h, --help                  Show this message
EOF
}

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROTOCOL_ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"
ENV_ROOT="${ENV_ROOT:-${COMET_TMA_ENV_ROOT:-$HOME/.cache/comet-tma/envs}}"
MANAGER="${MANAGER:-auto}"
PYTHON310="${PYTHON310:-python3.10}"
MEDIAR_SOURCE="${MEDIAR_SOURCE:-}"
MEDIAR_COMMIT="${MEDIAR_COMMIT:-0c936141292f76b54cfec9936b8936814b055029}"
CELLOTYPE_PYTHON="${CELLOTYPE_PYTHON:-python3.8}"
DOWNLOAD_CELLOTYPE=0
CELLOTYPE_FILES="tissuenet_model_0019999.pth"
METHODS="cellsam"
export PIP_NO_CACHE_DIR=1

while (($#)); do
    case "$1" in
        --methods) METHODS="$2"; shift 2 ;;
        --env-root) ENV_ROOT="$2"; shift 2 ;;
        --manager) MANAGER="$2"; shift 2 ;;
        --python310) PYTHON310="$2"; shift 2 ;;
        --mediar-source) MEDIAR_SOURCE="$2"; shift 2 ;;
        --mediar-commit) MEDIAR_COMMIT="$2"; shift 2 ;;
        --cellotype-python) CELLOTYPE_PYTHON="$2"; shift 2 ;;
        --download-cellotype) DOWNLOAD_CELLOTYPE=1; shift ;;
        --cellotype-files) CELLOTYPE_FILES="$2"; shift 2 ;;
        -h|--help) usage; exit 0 ;;
        *) echo "Unknown option: $1" >&2; usage >&2; exit 2 ;;
    esac
done

case "${MANAGER,,}" in
    auto)
        if command -v mamba >/dev/null 2>&1; then MANAGER="mamba"; else MANAGER="venv"; fi
        ;;
    mamba|venv) MANAGER="${MANAGER,,}" ;;
    *) echo "Unknown manager '$MANAGER'. Choose auto, mamba or venv." >&2; exit 2 ;;
esac
if [[ "$MANAGER" == "mamba" ]] && ! command -v mamba >/dev/null 2>&1; then
    echo "The mamba manager was requested, but 'mamba' is not on PATH." >&2
    exit 1
fi

VALID=(cellsam cellpose-sam cellpose stardist mediar instanseg evaluator cellotype)
IFS=',' read -r -a REQUESTED <<< "$METHODS"
SELECTED=()
for method in "${REQUESTED[@]}"; do
    method="${method,,}"
    if [[ "$method" == "all" ]]; then
        SELECTED=("${VALID[@]}")
        break
    fi
    if [[ ! " ${VALID[*]} " == *" $method "* ]]; then
        echo "Unknown method '$method'. Choose from ${VALID[*]} or all." >&2
        exit 2
    fi
    [[ " ${SELECTED[*]} " == *" $method "* ]] || SELECTED+=("$method")
done

mkdir -p "$ENV_ROOT"

new_environment() {
    local name="$1"
    local path="$ENV_ROOT/$name"
    if [[ ! -x "$path/bin/python" ]]; then
        case "$MANAGER" in
            mamba)
                mamba create --yes --prefix "$path" python=3.10 pip
                ;;
            venv)
                if ! "$PYTHON310" -m venv "$path" >/dev/null 2>&1; then
                    rm -rf "$path"
                    echo "python -m venv is unavailable. Using a user-installed virtualenv for $path." >&2
                    "$PYTHON310" -m pip install --user virtualenv >&2
                    "$PYTHON310" -m virtualenv "$path" >&2
                fi
                ;;
        esac
    fi
    printf '%s\n' "$path/bin/python"
}

install_requirements() {
    local name="$1"
    local requirements="$2"
    local python
    python="$(new_environment "$name")"
    "$python" -m pip install --upgrade pip
    "$python" -m pip install -r "$PROTOCOL_ROOT/$requirements"
    echo "Installed $name in $python"
}

for method in "${SELECTED[@]}"; do
    case "$method" in
        cellsam)
            python="$(new_environment cellsam)"
            "$python" -m pip install --upgrade pip
            "$python" -m pip install -r "$PROTOCOL_ROOT/docs/requirements-cellsam-python310.txt"
            "$python" -m pip install --no-deps --index-url https://download.pytorch.org/whl/cu128 torch==2.7.0+cu128 torchvision==0.22.0+cu128
            "$python" -m pip install --no-deps https://github.com/facebookresearch/segment-anything/archive/dca509fe793f601edb92606367a655c15ac00fdf.zip https://github.com/vanvalenlab/cellSAM/archive/b7ece01ca2a3b6110dc459ce28605fc3b84a3d1d.zip
            echo "Installed CellSAM. Obtain cellsam_base_v1.1.pt separately."
            ;;
        cellpose-sam)
            python="$(new_environment cellpose)"
            "$python" -m pip install --upgrade pip
            "$python" -m pip install --no-deps -r "$PROTOCOL_ROOT/docs/requirements-cellpose-python310.txt"
            "$python" -m pip install --no-deps --index-url https://download.pytorch.org/whl/cu126 torch==2.7.0+cu126 torchvision==0.22.0+cu126
            echo "Installed Cellpose-SAM. The cpsam model is obtained on first use."
            ;;
        cellpose) install_requirements cellpose-legacy docs/requirements-cellpose-legacy-python310.txt ;;
        stardist) install_requirements stardist docs/requirements-stardist-python310.txt ;;
        instanseg) install_requirements instanseg docs/requirements-instanseg-python310.txt ;;
        evaluator) install_requirements cellsegmentationevaluator docs/requirements-cellsegmentationevaluator-python310.txt ;;
        mediar)
            if [[ -z "$MEDIAR_SOURCE" ]]; then
                MEDIAR_SOURCE="$ENV_ROOT/mediar-source"
                if [[ ! -d "$MEDIAR_SOURCE/.git" ]]; then
                    git clone https://github.com/joonkeekim/mediar-napari.git "$MEDIAR_SOURCE"
                    git -C "$MEDIAR_SOURCE" checkout --detach "$MEDIAR_COMMIT"
                fi
            fi
            MEDIAR_SOURCE="$(cd "$MEDIAR_SOURCE" && pwd)"
            [[ -d "$MEDIAR_SOURCE/.git" ]] || { echo "MEDIAR source must be a git checkout: $MEDIAR_SOURCE" >&2; exit 1; }
            actual_commit="$(git -C "$MEDIAR_SOURCE" rev-parse HEAD)"
            [[ "$actual_commit" == "$MEDIAR_COMMIT" ]] || { echo "MEDIAR source commit mismatch. Expected $MEDIAR_COMMIT, found $actual_commit" >&2; exit 1; }
            [[ -f "$MEDIAR_SOURCE/requirements.txt" ]] || { echo "MEDIAR requirements.txt is missing" >&2; exit 1; }
            python="$(new_environment mediar)"
            "$python" -m pip install --upgrade pip
            "$python" -m pip install -r "$MEDIAR_SOURCE/requirements.txt"
            "$python" -m pip install napari napari-plugin-engine PyQt5
            "$python" -m pip install --editable "$MEDIAR_SOURCE"
            echo "Installed MEDIAR commit $MEDIAR_COMMIT in $python"
            ;;
        cellotype)
            echo "CelloType uses the official Python 3.8/Linux environment."
            if (( DOWNLOAD_CELLOTYPE )); then
                root="$ENV_ROOT/CelloType"
                if [[ ! -d "$root/.git" ]]; then
                    git clone https://github.com/maxpmx/CelloType.git "$root"
                fi
                IFS=',' read -r -a files <<< "$CELLOTYPE_FILES"
                (cd "$root" && "$CELLOTYPE_PYTHON" download.py "${files[@]}" --output-root "$root")
            fi
            ;;
    esac
done

echo "Environment setup finished. Model weights were not downloaded unless requested."
