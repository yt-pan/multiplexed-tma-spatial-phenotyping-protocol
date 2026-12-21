#!/usr/bin/env bash
set -euo pipefail
export PYTHONNOUSERSITE=1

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
METHODS="cellsam"
export PIP_NO_CACHE_DIR=1

install_torch_runtime() {
    local python="$1"
    local cuda_minor="$2"
    if [[ "$cuda_minor" == "128" ]]; then
        "$python" -m pip install --no-cache-dir \
            nvidia-cublas-cu12==12.8.3.14 nvidia-cuda-cupti-cu12==12.8.57 \
            nvidia-cuda-nvrtc-cu12==12.8.61 nvidia-cuda-runtime-cu12==12.8.57 \
            nvidia-cudnn-cu12==9.7.1.26 nvidia-cufft-cu12==11.3.3.41 \
            nvidia-cufile-cu12==1.13.0.11 nvidia-curand-cu12==10.3.9.55 \
            nvidia-cusolver-cu12==11.7.2.55 nvidia-cusparse-cu12==12.5.7.53 \
            nvidia-cusparselt-cu12==0.6.3 nvidia-nccl-cu12==2.26.2 \
            nvidia-nvjitlink-cu12==12.8.61 nvidia-nvtx-cu12==12.8.55 triton==3.3.0
    else
        "$python" -m pip install --no-cache-dir \
            nvidia-cublas-cu12==12.6.4.1 nvidia-cuda-cupti-cu12==12.6.80 \
            nvidia-cuda-nvrtc-cu12==12.6.77 nvidia-cuda-runtime-cu12==12.6.77 \
            nvidia-cudnn-cu12==9.5.1.17 nvidia-cufft-cu12==11.3.0.4 \
            nvidia-cufile-cu12==1.11.1.6 nvidia-curand-cu12==10.3.7.77 \
            nvidia-cusolver-cu12==11.7.1.2 nvidia-cusparse-cu12==12.5.4.2 \
            nvidia-cusparselt-cu12==0.6.3 nvidia-nccl-cu12==2.26.2 \
            nvidia-nvjitlink-cu12==12.6.85 nvidia-nvtx-cu12==12.6.77 triton==3.3.0
    fi
}

write_cuda_activation_hook() {
    local path="$1"
    local hook="$path/etc/conda/activate.d/comet-tma-cuda.sh"
    mkdir -p "$(dirname "$hook")"
    {
        echo 'for _comet_tma_cuda_lib in "$CONDA_PREFIX"/lib/python3.10/site-packages/nvidia/*/lib; do'
        echo '    if [[ -d "$_comet_tma_cuda_lib" ]]; then'
        echo '        export LD_LIBRARY_PATH="$_comet_tma_cuda_lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"'
        echo '    fi'
        echo 'done'
        echo 'unset _comet_tma_cuda_lib'
    } > "$hook"
}

while (($#)); do
    case "$1" in
        --methods) METHODS="$2"; shift 2 ;;
        --env-root) ENV_ROOT="$2"; shift 2 ;;
        --manager) MANAGER="$2"; shift 2 ;;
        --python310) PYTHON310="$2"; shift 2 ;;
        --mediar-source) MEDIAR_SOURCE="$2"; shift 2 ;;
        --mediar-commit) MEDIAR_COMMIT="$2"; shift 2 ;;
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

VALID=(cellsam cellpose-sam cellpose stardist mediar instanseg evaluator)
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
                mamba create --yes --prefix "$path" --file "$PROTOCOL_ROOT/docs/model-linux-64.lock" >&2
                ;;
            venv)
                if ! "$PYTHON310" -m venv "$path" >/dev/null 2>&1; then
                    echo "Falling back to virtualenv" >&2
                    echo "python -m venv is unavailable. Using a user-installed virtualenv for $path." >&2
                    "$PYTHON310" -m pip install --user virtualenv >&2
                    "$PYTHON310" -m virtualenv "$path" >&2
                fi
                ;;
        esac
    fi
    printf '%s\n' "$path/bin/python"
}

install_cpu_torch() {
    "$1" -m pip install --index-url https://download.pytorch.org/whl/cpu --no-deps torch==2.7.0+cpu torchvision==0.22.0+cpu
    "$1" -m pip install -c "$PROTOCOL_ROOT/docs/linux/$2.txt" torch==2.7.0+cpu torchvision==0.22.0+cpu
}

install_requirements() {
    local name="$1"
    local requirements="$2"
    local python
    python="$(new_environment "$name")"
    if [[ "$name" == cellpose-legacy || "$name" == instanseg ]]; then
        install_cpu_torch "$python" "$name"
    fi
    "$python" -m pip install -c "$PROTOCOL_ROOT/docs/linux/$name.txt" -r "$PROTOCOL_ROOT/$requirements"
    echo "Installed $name in $python"
}

for method in "${SELECTED[@]}"; do
    case "$method" in
        cellsam)
            python="$(new_environment cellsam)"
            "$python" -m pip install --no-deps -r "$PROTOCOL_ROOT/docs/requirements-cellsam-python310.txt"
            "$python" -m pip install --no-deps --index-url https://download.pytorch.org/whl/cu128 torch==2.7.0+cu128 torchvision==0.22.0+cu128
            install_torch_runtime "$python" 128
            write_cuda_activation_hook "$ENV_ROOT/cellsam"
            "$python" -m pip install --no-deps https://github.com/facebookresearch/segment-anything/archive/dca509fe793f601edb92606367a655c15ac00fdf.zip "git+https://github.com/vanvalenlab/cellSAM.git@362a8e521bcd7313d5cb280bcd4cfc12977c1e9f"
            echo "Installed CellSAM v1.2 source. Provide cellsam_general.pt or cellsam_extra.pt separately and verify the registry hash."
            ;;
        cellpose-sam)
            python="$(new_environment cellpose)"
            "$python" -m pip install --no-deps -r "$PROTOCOL_ROOT/docs/requirements-cellpose-python310.txt"
            "$python" -m pip install --no-deps --index-url https://download.pytorch.org/whl/cu126 torch==2.7.0+cu126 torchvision==0.22.0+cu126
            install_torch_runtime "$python" 126
            write_cuda_activation_hook "$ENV_ROOT/cellpose"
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
            install_cpu_torch "$python" mediar
            "$python" -m pip install -c "$PROTOCOL_ROOT/docs/linux/mediar.txt" "torch==2.7.0+cpu" "torchvision==0.22.0+cpu" monai==1.4.0 fastremap scikit-image scipy tifffile pretrainedmodels timm==0.9.16 efficientnet-pytorch gdown==5.2.0
            echo "Installed the headless MEDIAR dependencies. Pass --mediar-root $MEDIAR_SOURCE"
        ;;
    esac
done

echo "Environment setup finished. Model weights were not downloaded unless requested."
