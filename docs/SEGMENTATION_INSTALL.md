# Selective installation for segmentation methods

The segmentation benchmark does not require every model environment. The main
workflow needs the image environment and CellSAM. Install only the comparators
you intend to run. The package does not download large model weights by
default.

## Install the main workflow

Use the existing image, CellSAM, R and CELESTA instructions in
[`INSTALL.md`](INSTALL.md). The optional method environments can be added with
the selector script.

```powershell
powershell -ExecutionPolicy Bypass -File scripts/install_segmentation_envs.ps1 `
  -Methods cellsam `
  -Python310 C:\Python310\python.exe
```

## Install selected comparators

Each method is isolated because the model APIs and dependency versions differ.

```powershell
powershell -ExecutionPolicy Bypass -File scripts/install_segmentation_envs.ps1 `
  -Methods cellpose-sam,cellpose,stardist `
  -Python310 C:\Python310\python.exe
```

The selector creates the following environments under `EnvRoot`.

| Selection | Environment | Package or model | Weight behavior |
|---|---|---|---|
| `cellsam` | `cellsam` | CellSAM source commit `b7ece01...` | Obtain the v1.1 checkpoint separately |
| `cellpose-sam` | `cellpose` | `cellpose==4.0.2`, `cpsam` | Obtained on first use |
| `cellpose` | `cellpose-legacy` | `cellpose==3.1.1.1`, `cyto3` | Obtained on first use |
| `stardist` | `stardist` | `stardist==0.9.1` | Pretrained model obtained on first use |
| `mediar` | `mediar` | `mediar==0.0.1` | Supply the retained MEDIAR model directory |
| `instanseg` | `instanseg` | `instanseg-torch==0.1.2` | Selected model obtained on first use |
| `evaluator` | `cellsegmentationevaluator` | `CellSegmentationEvaluator==1.5.17` | No model weights |
| `cellotype` | platform-specific | official CelloType package | Download selected checkpoint only |

## Install all package-managed environments

This creates the CellSAM, Cellpose-SAM, ordinary Cellpose, StarDist, MEDIAR,
InstanSeg and evaluator environments. It still does not download their model
weights.

```powershell
powershell -ExecutionPolicy Bypass -File scripts/install_segmentation_envs.ps1 `
  -Methods all `
  -Python310 C:\Python310\python.exe
```

CelloType is included in the method registry, but its official environment is
Python 3.8 with Detectron2, MaskDINO and compiled CUDA operators. The current
upstream instructions target Linux. The selector therefore prints the
platform-specific instructions instead of pretending that a Windows venv is a
compatible CelloType environment.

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
  --method-python cellpose_sam="$ENVROOT/cellpose/Scripts/python.exe" \
  --method-python cellpose="$ENVROOT/cellpose-legacy/Scripts/python.exe" \
  --method-python stardist="$ENVROOT/stardist/Scripts/python.exe" \
  --metrics none
```

If a selected environment or checkpoint is unavailable, omit that method or
use `--continue-on-error` to record the failure while retaining the successful
method outputs. Do not interpret an unavailable backend as a negative
benchmark result.
