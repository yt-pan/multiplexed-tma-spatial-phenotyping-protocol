# Installation

This guide installs the protocol with [Mamba](https://mamba.readthedocs.io/)
environments. Micromamba is also supported when the command is available as
`mamba`. Each environment has one purpose, so users can install the image
workflow, a subset of segmentation methods or the complete comparison set.

## Prerequisites

Install Git, Bash, Mamba or Micromamba and a working NVIDIA driver when GPU
inference is planned. Use a new directory for each analysis. Keep the protocol
checkout and the generated results in separate directories.

```bash
git clone --branch release/1.0.0-rc.8 \
  https://github.com/yt-pan/multiplexed-tma-spatial-phenotyping-protocol.git
cd multiplexed-tma-spatial-phenotyping-protocol
sha256sum -c SHA256SUMS.txt
```

Expected checksum output

```text
README.md: OK
```

Choose a user-owned environment directory. The example uses a conventional
cache location and does not depend on a particular computer or checkout path.

```bash
export COMET_TMA_ENV_ROOT="${COMET_TMA_ENV_ROOT:-$HOME/.cache/comet-tma/envs}"
mkdir -p "$COMET_TMA_ENV_ROOT"
```

## Image environment

Create the environment with Python 3.10 and install the pinned image and
offline-check dependencies.

```bash
mamba create -y -p "$COMET_TMA_ENV_ROOT/images" python=3.10 pip
mamba run -p "$COMET_TMA_ENV_ROOT/images" python -m pip install \
  -r docs/requirements-images-linux-python310-resolved.txt
mamba run -p "$COMET_TMA_ENV_ROOT/images" python -m pip check
export IM="$COMET_TMA_ENV_ROOT/images/bin/python"
```

Expected output from the dependency check

```text
No broken requirements found.
```

Use `IM` for tissue segmentation, quality control, feature extraction, the
optional benchmark and the packaged regression checks.

## Main model environments

CellSAM and Cellpose-SAM use separate environments because their model APIs
and PyTorch builds differ.

```bash
bash scripts/install_segmentation_envs.sh --manager mamba --env-root "$COMET_TMA_ENV_ROOT" --methods cellsam,cellpose-sam
export CELLSAM_PYTHON_BIN="$COMET_TMA_ENV_ROOT/cellsam/bin/python"
export CELLPOSE_SAM_PYTHON_BIN="$COMET_TMA_ENV_ROOT/cellpose/bin/python"
export SAM="$CELLSAM_PYTHON_BIN"
export CP="$CELLPOSE_SAM_PYTHON_BIN"
export R_SCRIPT_BIN="$COMET_TMA_ENV_ROOT/celesta/bin/Rscript"
```

### CellSAM v1.2 weights

Sign in to [CellSAM on Hugging Face](https://huggingface.co/vanvalenlab/cellsam)
and review the non-commercial licence before downloading
`cellsam-models_v1.2.tar.gz`. For the published comparisons, use the general
checkpoint. Run these commands from the protocol directory with the archive
in your Downloads folder.

```bash
mkdir -p "$HOME/.deepcell/models"
tar -xzf "$HOME/Downloads/cellsam-models_v1.2.tar.gz" -C "$HOME/.deepcell/models" cellsam_v1.2/cellsam_general.pt
echo "e3e3b5ab41cd35fa80d7442fa83f0c092ddffabe2468c016590b9dfc1b5ddd3e  $HOME/.deepcell/models/cellsam_v1.2/cellsam_general.pt" | sha256sum -c -
```

The expected output ends in `cellsam_general.pt: OK`. If you store the file
elsewhere, use `--checkpoint` in Steps 3 and 4 or `--model` in
`examples/core03/replay.py`. The ImmuNet commands use the default path
above. The registry also accepts `cellsam_extra.pt` for separate experiments.
All reported CellSAM results use `cellsam_general.pt`.

## CELESTA environment

Create an R environment with Mamba, then install the recorded CELESTA revision
and its R dependencies from CRAN. This uses the public source repository and
does not rely on a platform-specific binary package archive.

```bash
mamba create -y -c conda-forge -p "$COMET_TMA_ENV_ROOT/celesta" \
  r-base=4.4.1 r-remotes cxx-compiler
mamba run -p "$COMET_TMA_ENV_ROOT/celesta" Rscript -e \
  'install.packages(c("Rmixmod", "ggplot2", "reshape2", "spdep", "sf", "units", "zeallot"), repos="https://cloud.r-project.org")'
mamba run -p "$COMET_TMA_ENV_ROOT/celesta" Rscript -e \
  'remotes::install_github("plevritis/CELESTA@e5e92ffcef5ccada8053c2e042f34c446b6b3565", upgrade="never")'
mamba run -p "$COMET_TMA_ENV_ROOT/celesta" Rscript -e \
  'library(CELESTA); library(Rmixmod); print(R.version.string); print(packageVersion("CELESTA"))'
export R_LIBS_USER="$COMET_TMA_ENV_ROOT/celesta/lib/R/library"
```

The package manifest in `docs/R-packages.csv` records the expected versions.
The C++ compiler is used when CRAN installs `Rmixmod` from source. If a platform requires additional system libraries for `sf` or `units`, install them through the platform package manager before running the R command.

## Optional segmentation methods

The selector uses Mamba by default when it is available. Passing
`--manager mamba` makes that choice explicit and creates one isolated prefix
per selected method. It does not download model weights unless a method's
upstream package performs a first-use download.

```bash
bash scripts/install_segmentation_envs.sh \
  --manager mamba \
  --env-root "$COMET_TMA_ENV_ROOT" \
  --methods cellpose-sam,cellpose,stardist,mediar,instanseg,evaluator
```

The available method IDs are `cellsam`, `cellpose-sam`, `cellpose`, `stardist`,
`mediar`, `instanseg` and `evaluator`. Use `--methods all` to install every
package-managed environment.

The method versions, source revisions, checkpoint names and hashes are listed
in `docs/segmentation_methods.json`. The complete installation matrix is in
the [selective installation guide](https://github.com/yt-pan/multiplexed-tma-spatial-phenotyping-protocol/blob/release/1.0.0-rc.8/docs/SEGMENTATION_INSTALL.md).

## Verify the installation

```bash
"$IM" tests/regression.py
"$IM" tests/segmentation_regression.py
```

Expected summary shapes are `Ran 23 tests ... OK` and `Ran 8 tests ... OK`.
The exact timing and test ordering can vary with the host system.
