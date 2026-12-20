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
git clone --branch 1.0.0-rc.8 \
  https://github.com/yt-pan/multiplexed-tma-spatial-phenotyping-protocol.git
cd multiplexed-tma-spatial-phenotyping-protocol
sha256sum -c SHA256SUMS.txt
```

Expected checksum output

```text
SHA256SUMS.txt: OK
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
mamba create -y -p "$COMET_TMA_ENV_ROOT/cellsam" python=3.10 pip
mamba run -p "$COMET_TMA_ENV_ROOT/cellsam" python -m pip install \
  -r docs/requirements-cellsam-python310.txt
mamba run -p "$COMET_TMA_ENV_ROOT/cellsam" python -m pip install --no-deps \
  --index-url https://download.pytorch.org/whl/cu128 \
  torch==2.7.0+cu128 torchvision==0.22.0+cu128
export CELLSAM_PYTHON_BIN="$COMET_TMA_ENV_ROOT/cellsam/bin/python"

mamba create -y -p "$COMET_TMA_ENV_ROOT/cellpose-sam" python=3.10 pip
mamba run -p "$COMET_TMA_ENV_ROOT/cellpose-sam" python -m pip install --no-deps \
  -r docs/requirements-cellpose-python310.txt
mamba run -p "$COMET_TMA_ENV_ROOT/cellpose-sam" python -m pip install --no-deps \
  --index-url https://download.pytorch.org/whl/cu126 \
  torch==2.7.0+cu126 torchvision==0.22.0+cu126
export CELLPOSE_SAM_PYTHON_BIN="$COMET_TMA_ENV_ROOT/cellpose-sam/bin/python"
```

Download the model weights from the upstream projects and retain their
SHA-256 values in the run provenance. The release does not redistribute third-
party checkpoints.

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
`mediar`, `instanseg`, `evaluator` and `cellotype`. Use `--methods all` to
install every package-managed environment. CelloType is handled separately
because its official inference stack requires Python 3.8, Detectron2, MaskDINO
and compiled operators.

```bash
bash scripts/install_segmentation_envs.sh \
  --manager mamba \
  --env-root "$COMET_TMA_ENV_ROOT" \
  --methods cellotype \
  --cellotype-python python3.8 \
  --download-cellotype \
  --cellotype-files tissuenet_model_0019999.pth
```

The method versions, source revisions, checkpoint names and hashes are listed
in `docs/segmentation_methods.json`. The complete installation matrix is in
the [selective installation guide](https://github.com/yt-pan/multiplexed-tma-spatial-phenotyping-protocol/blob/1.0.0-rc.8/docs/SEGMENTATION_INSTALL.md).

## Verify the installation

```bash
"$IM" tests/regression.py
"$IM" tests/segmentation_regression.py
```

Expected summary shapes are `Ran 22 tests ... OK` and `Ran 6 tests ... OK`.
The exact timing and test ordering can vary with the host system.
