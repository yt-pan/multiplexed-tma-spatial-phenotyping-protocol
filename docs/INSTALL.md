# Installation

Use Linux x86-64 with Bash, Git, curl, GNU tar and [Mamba](https://mamba.readthedocs.io/). A CPU is sufficient for the complete Core03 example with seeded watershed and CELESTA. The seven-method comparison also uses CellSAM with PyTorch 2.7.0 (CUDA 12.8) and Cellpose-SAM with PyTorch 2.7.0 (CUDA 12.6). For these analyses, use an NVIDIA GPU with a driver compatible with both runtimes. The environments supply the CUDA libraries.

## Download the protocol

```bash
git clone --branch 1.0.0-rc.9 \
  https://github.com/yt-pan/multiplexed-tma-spatial-phenotyping-protocol.git
cd multiplexed-tma-spatial-phenotyping-protocol
sha256sum -c SHA256SUMS.txt
```

Each listed file should pass the checksum test. Run the remaining commands from the directory containing `scripts/`, `examples/` and `benchmark/`. Keep the adjacent directory writable for analysis results.

## Install image analysis and CELESTA

Use fresh environments for this release. The two Linux package lists specify the Python 3.10 and R 4.5.3 environments, including compiled libraries. The installation script checks the source archives in `docs/R-linux-sources.csv` before compiling R packages, including CELESTA at commit `e5e92ffcef5ccada8053c2e042f34c446b6b3565`.

```bash
mamba create -y -p "$HOME/.cache/comet-tma/envs/images" --file docs/images-linux-64.lock
mamba run -p "$HOME/.cache/comet-tma/envs/images" python -m pip check
mamba create -y -p "$HOME/.cache/comet-tma/envs/celesta" --file docs/celesta-linux-64.lock
mamba run -p "$HOME/.cache/comet-tma/envs/celesta" bash scripts/install_celesta_linux.sh
```

Check channel handling, coordinate ranges, label preservation, method selection and table joins. Expect 25 general tests and 11 segmentation tests to pass. These tests use small fixtures and require no model downloads.

```bash
export R_SCRIPT_BIN="$HOME/.cache/comet-tma/envs/celesta/bin/Rscript"
mamba run -p "$HOME/.cache/comet-tma/envs/images" python tests/regression.py
mamba run -p "$HOME/.cache/comet-tma/envs/images" python tests/segmentation_regression.py
```

Continue to the [Quickstart](https://yt-pan.github.io/comet_website/quickstart.html) for the CPU example.

## Install additional cell segmentation methods

For the [seven-method comparison](https://yt-pan.github.io/comet_website/tutorials/segmentation.html), install all six models and CellSegmentationEvaluator. Each has a separate environment. Seeded watershed is already available in the image environment.

```bash
bash scripts/install_segmentation_envs.sh --manager mamba --methods all
```

For a smaller comparison, replace `all` with a comma-separated list drawn from `cellsam`, `cellpose-sam`, `cellpose`, `stardist`, `mediar`, `instanseg` and `evaluator`. For example, `instanseg,evaluator` installs the tools for paired whole-cell and nuclear masks. Include only the selected models in Step 3 and omit arguments for unused environments.

### CellSAM v1.2

Sign in to [Hugging Face](https://huggingface.co/vanvalenlab/cellsam), review the non-commercial licence and download `cellsam-models_v1.2.tar.gz` to your Downloads folder. Extract the general model used in every CellSAM example.

```bash
mkdir -p "$HOME/.deepcell/models"
tar -xzf "$HOME/Downloads/cellsam-models_v1.2.tar.gz" -C "$HOME/.deepcell/models" cellsam_v1.2/cellsam_general.pt
echo "e3e3b5ab41cd35fa80d7442fa83f0c092ddffabe2468c016590b9dfc1b5ddd3e  $HOME/.deepcell/models/cellsam_v1.2/cellsam_general.pt" | sha256sum -c -
```

The final line should end in `cellsam_general.pt: OK`. Keep the weights in this location for the ImmuNet analysis.

### MEDIAR

The installer checks out the [MEDIAR source](https://github.com/joonkeekim/mediar-napari/tree/0c936141292f76b54cfec9936b8936814b055029). Download both weights from the authors’ shared folder. Run the following commands once after installation.

```bash
mkdir -p "$HOME/.cache/comet-tma/envs/mediar-source/weights"
mamba run -p "$HOME/.cache/comet-tma/envs/mediar" gdown --folder \
  https://drive.google.com/drive/folders/1nDNtnnx3itkfe6_pLEiuoKz9i3hCtLjF \
  -O "$HOME/.cache/comet-tma/envs/mediar-source/weights/"
ln -s mediar-napari/main_model.pth "$HOME/.cache/comet-tma/envs/mediar-source/weights/main_model.pth"
ln -s mediar-napari/sub_model.pth "$HOME/.cache/comet-tma/envs/mediar-source/weights/sub_model.pth"
mamba run -p "$HOME/.cache/comet-tma/envs/images" python scripts/check_model_files.py mediar
```

### Check the remaining models

Cellpose, Cellpose-SAM, StarDist and InstanSeg obtain model files during installation or first use. Allow network access on the first run. After completing Step 3 for all seven methods, check the eight files against `docs/segmentation_methods.json`.

```bash
mamba run -p "$HOME/.cache/comet-tma/envs/images" python scripts/check_model_files.py
```

Each line should end in `OK`. For a subset, append the model names separated by spaces. Use `cellpose_sam` for the SAM model in this check.

## Environment names used in supplementary scripts

Only the supplementary benchmark pages use the following Bash abbreviations. The public tutorial calls the environments directly.

```bash
export COMET_TMA_ENV_ROOT="$HOME/.cache/comet-tma/envs"
export IM="$COMET_TMA_ENV_ROOT/images/bin/python"
export SAM="$COMET_TMA_ENV_ROOT/cellsam/bin/python"
export CP="$COMET_TMA_ENV_ROOT/cellpose/bin/python"
export R_SCRIPT_BIN="$COMET_TMA_ENV_ROOT/celesta/bin/Rscript"
export R_LIBS_USER="$COMET_TMA_ENV_ROOT/celesta/lib/R/library"
export CELLSAM_PYTHON_BIN="$SAM"
export CELLPOSE_SAM_PYTHON_BIN="$CP"
```
