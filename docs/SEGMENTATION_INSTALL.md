# Selective installation for segmentation methods

Run these commands from a Bash shell on Ubuntu or WSL2 Ubuntu. The selector
creates isolated environments only for the methods you choose and keeps pip's
download cache disabled to limit disk use. It does not copy the protocol or
the input data into the WSL filesystem.

The segmentation benchmark does not require every model environment. The main
workflow needs the image environment and CellSAM. Install only the comparators
you intend to run. The package does not download large model weights by
default.

## Install the main workflow

Use the existing image, CellSAM, R and CELESTA instructions in
[`INSTALL.md`](INSTALL.md). The optional method environments can be added with
the selector script.

```bash
bash scripts/install_segmentation_envs.sh \
  --methods cellsam \
  --python310 python3.10
```

## Install selected comparators

Each method is isolated because the model APIs and dependency versions differ.

```bash
bash scripts/install_segmentation_envs.sh \
  --methods cellpose-sam,cellpose,stardist \
  --python310 python3.10
```

The selector creates the following environments under `EnvRoot`.

If `python -m venv` reports that `ensurepip` is unavailable, the selector
installs `virtualenv` in the user site and uses it for the requested method.

| Selection | Environment | Package or model | Weight behavior |
|---|---|---|---|
| `cellsam` | `cellsam` | CellSAM source commit `b7ece01...` | Obtain the v1.1 checkpoint separately |
| `cellpose-sam` | `cellpose` | `cellpose==4.0.2`, `cpsam` | Obtained on first use |
| `cellpose` | `cellpose-legacy` | `cellpose==3.1.1.1`, `cyto3` | Obtained on first use |
| `stardist` | `stardist` | `numpy<2`, `tensorflow==2.15.1`, `stardist==0.9.1` | `2D_versatile_fluo` obtained on first use |
| `mediar` | `mediar` | official `joonkeekim/mediar-napari` source plus its `requirements.txt` | Supply the retained MEDIAR model directory |
| `instanseg` | `instanseg` | `instanseg-torch==0.1.2` | Selected model obtained on first use |
| `evaluator` | `cellsegmentationevaluator` | `CellSegmentationEvaluator==1.5.17` | No model weights |
| `cellotype` | platform-specific | official CelloType package | Download selected checkpoint only |

## Install all package-managed environments

This creates the CellSAM, Cellpose-SAM, ordinary Cellpose, StarDist, MEDIAR,
InstanSeg and evaluator environments. It still does not download their model
weights.

```bash
bash scripts/install_segmentation_envs.sh \
  --methods all \
  --python310 python3.10
```

CelloType is included in the method registry, but its official environment is
Python 3.8 with Detectron2, MaskDINO and compiled CUDA operators. The current
upstream instructions target Linux. The selector therefore prints the
platform-specific instructions instead of treating a generic venv as a
compatible CelloType environment.

MEDIAR is also installed from its public source repository because it is not
published as a PyPI distribution. The selector clones the repository into
`EnvRoot/mediar-source` when `--mediar-source` is omitted and checks out source
commit `0c936141292f76b54cfec9936b8936814b055029`. To use a retained local
checkout and the corresponding weights, pass its path explicitly with
`--mediar-source`. The local checkout must be at the same commit.

```bash
bash scripts/install_segmentation_envs.sh \
  --methods mediar \
  --mediar-source "$HOME/software/mediar-napari" \
  --python310 python3.10
```

To download a selected CelloType checkpoint through the same selector, add
`--download-cellotype`. This downloads only the filenames provided through
`--cellotype-files` and verifies them using the official asset table.

```bash
bash scripts/install_segmentation_envs.sh \
  --methods cellotype \
  --cellotype-python python3.8 \
  --download-cellotype \
  --cellotype-files tissuenet_model_0019999.pth
```

## Download CelloType weights

The official CelloType repository provides a verified downloader. It downloads
the checkpoint files from the public Zenodo record and checks their SHA-256
digests. The downloader itself only needs Python and does not require the
CelloType machine-learning dependencies.

```bash
git clone https://github.com/maxpmx/CelloType.git
cd CelloType
python download.py --list
python download.py tissuenet_model_0019999.pth
```

Other available checkpoints include `crc_model_0005999.pth`,
`xenium_model_0001499.pth` and `cellpose_model_0001999.pth`. Use a checkpoint
whose training data and channel contract match the intended benchmark. The
download script stores files under `models/` and records the hashes in its
asset table.

CelloType is exposed in the COMET runner through `--method-command` or
`--precomputed` because its model choice determines both the expected image
channels and the class vocabulary. A downloaded checkpoint alone does not
make an arbitrary COMET panel a valid CelloType input. Record the exact
checkpoint, configuration file, channel mapping and output mask in
`segmentation_provenance.json`.

## Run only the methods that were installed

For example, this runs the two Cellpose variants and StarDist. The remaining
methods do not need to be installed.

```bash
bash scripts/step03_cell_segmentation/run_step03_segmentation_benchmark.sh \
  --input-dir ../run/02_tissue/Slide \
  --output-dir ../run/03_benchmark \
  --methods cellpose_sam,cellpose,stardist \
  --method-python cellpose_sam="$ENVROOT/cellpose/bin/python" \
  --method-python cellpose="$ENVROOT/cellpose-legacy/bin/python" \
  --method-python stardist="$ENVROOT/stardist/bin/python" \
  --metrics none
```

If a selected environment or checkpoint is unavailable, omit that method or
use `--continue-on-error` to record the failure while retaining the successful
method outputs. Do not interpret an unavailable backend as a negative
benchmark result.

## Installation and runtime checks

The release candidate was checked with fresh, package-managed environments and
with the retained model environments. The runtime check used a real 256 by 256
crop from `202505/2_DAPI_CD45_label.tiff` where the backend supported that
input. The count is a smoke-test output and is not a biological result.

| Selection | Installation check | Runtime check | Result |
|---|---|---|---|
| `cellpose` | Fresh Python 3.10 venv, `cellpose==3.1.1.1` | `cyto3` on a real crop | Passed, 43 instances |
| `stardist` | Fresh Python 3.10 venv with `numpy<2`, `tensorflow==2.15.1`, `stardist==0.9.1` | `2D_versatile_fluo` on a real crop | Passed after the NumPy and TensorFlow pins were added |
| `mediar` | Requirements install completed in the retained MEDIAR environment | MEDIAR worker on a real crop with recorded `main_model.pth` and `sub_model.pth` | Passed |
| `instanseg` | Requirements install and model package import | `fluorescence_nuclei_and_cells`, model version `0.1.1`, on a real crop | Passed |
| `evaluator` | `CellSegmentationEvaluator==1.5.17` import | Synthetic evaluator regression and metric generation | Passed |
| `cellotype` | Official repository clone and `download.py --list` | Full model inference | Download table passed. Full inference remains platform-specific and requires the official Python 3.8/Linux Detectron2 and MaskDINO environment plus a selected checkpoint |

The Bash selector resolves all requirement files relative to the release tree,
checks the exit code of every external command and uses a separate
`--cellotype-python` argument for the official CelloType Python 3.8 downloader.
This allows the script to be called from outside the package directory and
prevents a failed pip or git command from being reported as a successful
installation. The PowerShell selector remains for legacy Windows users.
