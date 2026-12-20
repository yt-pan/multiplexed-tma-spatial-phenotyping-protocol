# Environment reconstruction for 1.0.0-rc.8

Run commands in Bash from the extracted Protocol directory. Ubuntu 22.04 or
WSL2 Ubuntu is the reference environment. Keep installed environments outside
the release tree. Python 3.10, R 4.4.1 and a compatible NVIDIA driver are
recommended for GPU inference. The optional Windows PowerShell selector is
retained for legacy users. The Linux selector is
`scripts/install_segmentation_envs.sh`.

## Image analysis and checks

~~~bash
P310='python3.10'
ENVROOT="$(cd .. && pwd)/comet-env"
mkdir -p "$ENVROOT"
"$P310" -m venv "$ENVROOT/images"
export IM="$ENVROOT/images/bin/python"
"$IM" -m pip install -r docs/requirements-images-linux-python310-resolved.txt
"$IM" -m pip check
"$IM" benchmark/offline.py
~~~

The optional transcript projection in benchmark/project_rna.py additionally uses pyarrow==20.0.0. The Linux requirements file fixes the direct and transitive image dependencies. Activate the image environment with the following command.

~~~bash
source "$ENVROOT/images/bin/activate"
~~~

## R library and CELESTA

Use R 4.4.1 with a fresh library path. The checked-in checksum installer targets Windows binary packages. For Linux, install CELESTA from the source and package versions recorded in `R-sources.csv` and `R-packages.csv`, then run the package checks below.

~~~bash
export R_LIBS_USER="$ENVROOT/R44"
mkdir -p "$R_LIBS_USER" "$ENVROOT/R-cache"
Rscript -e 'print(.libPaths()); print(R.version.string)'
Rscript -e 'print(.libPaths()); library(CELESTA); print(packageVersion("Rmixmod"))'
"$IM" tests/regression.py
~~~

The first library path should be the selected folder. Keep R_LIBS_USER set for replays and benchmarks. The tested CELESTA revision is e5e92ffcef5ccada8053c2e042f34c446b6b3565. The process-local wrapper in Step 10 depends on this implementation. It passes a fixed seed to Rmixmod, tries up to four consecutive alternatives only after a failed fit, and records the successful seeds. Do not interchange versions without rechecking the output.

## CellSAM

Use a dedicated Python 3.10.16 environment. The archived source revisions are pinned because the model package’s declared version does not uniquely identify it. Install dependencies separately to avoid an unpinned Git reference. The selector disables pip caching to avoid permission problems in shared environments.

~~~bash
"$P310" -m venv "$ENVROOT/cellsam"
export CELLSAM_PYTHON_BIN="$ENVROOT/cellsam/bin/python"
SAM="$CELLSAM_PYTHON_BIN"
"$SAM" -m pip install pip==25.1
"$SAM" -m pip install -r docs/requirements-cellsam-python310.txt
"$SAM" -m pip install --no-deps --index-url https://download.pytorch.org/whl/cu128 torch==2.7.0+cu128 torchvision==0.22.0+cu128
"$SAM" -m pip install --no-deps https://github.com/facebookresearch/segment-anything/archive/dca509fe793f601edb92606367a655c15ac00fdf.zip https://github.com/vanvalenlab/cellSAM/archive/b7ece01ca2a3b6110dc459ce28605fc3b84a3d1d.zip
"$SAM" -m pip check
"$SAM" -c 'import cellSAM,torch; assert torch.cuda.is_available(); print(torch.cuda.get_device_name())'
~~~

Obtain the v1.1 base weights through [CellSAM](https://github.com/vanvalenlab/cellSAM/tree/b7ece01ca2a3b6110dc459ce28605fc3b84a3d1d) under the provider’s terms. Use the file cellsam_base_v1.1.pt in the .cellsam_assets folder in the Python user home, or pass --model PATH to replay.py and --weights PATH to benchmark/models.py. SHA-256 must equal fc09b0c4ed0351fd9e61c0e12f465fd3053ea381080f1eda601984011758cce4. Checkpoint access is separate from package installation. The release contains no credentials or weights.

## Cellpose-SAM comparator only

~~~bash
"$P310" -m venv "$ENVROOT/cpsam"
export CP="$ENVROOT/cpsam/bin/python"
"$CP" -m pip install pip==25.1
"$CP" -m pip install --no-deps -r docs/requirements-cellpose-python310.txt
"$CP" -m pip install --no-deps --index-url https://download.pytorch.org/whl/cu126 torch==2.7.0+cu126 torchvision==0.22.0+cu126
"$CP" -m pip check
"$CP" -c 'from cellpose import models; import torch; assert torch.cuda.is_available()'
~~~

Obtain the cpsam checkpoint from [Cellpose](https://github.com/MouseLand/cellpose) under its terms. For all examples place it under .cellpose/models/cpsam in the Python user home. Its SHA-256 is e1440429eb384f95afe32bcba6510f90d518eaedc917ede549bed6804004abe2. The inventory files record the original environments including optional packages. The requirements files target inference without notebooks or a GUI.

## Optional multi-method segmentation benchmark

The method runner starts each backend with the interpreter supplied by
`--method-python method=PATH`. The local environment inventory used while
implementing this release reported the following versions.

| Method | Python environment | Recorded package or model |
|---|---|---|
| CellSAM | `cellsam` | `cellSAM==0.0.dev1`, source commit `b7ece01...`, base v1.1 checkpoint hash in the registry |
| Cellpose-SAM | `cellpose` | `cellpose==4.0.2`, `cpsam` checkpoint hash in the registry |
| Cellpose | `cellpose-legacy` | `cellpose==3.1.1.1`, built-in `cyto3` model |
| StarDist | `stardist` | `stardist==0.9.1`, `2D_versatile_fluo`, weights and thresholds hashes in the registry |
| MEDIAR | `mediar-napari` | public source repository, `requirements.txt`, `napari` and Qt support, plus two local model hashes in the registry |
| InstanSeg | user supplied | model `fluorescence_nuclei_and_cells` version 0.1.1 and checkpoint hash in the registry |
| CelloType | official Python 3.8/Linux | `cellotype==0.1`, official downloader, selected checkpoint hashes in the registry |
| CellSegmentationEvaluator | `cellsegmentationevaluator` | package `1.5.17` in the retained local environment |

The complete records are in [`segmentation_methods.json`](segmentation_methods.json).
The method-selection and weight-download instructions are in
[`SEGMENTATION_INSTALL.md`](SEGMENTATION_INSTALL.md).
The release does not embed third-party weights. When a method uses a local
checkpoint, pass its path through the method-specific option and retain the
generated `segmentation_provenance.json` with the results.

Create the legacy Cellpose environment separately from the Cellpose-SAM
environment. The non-SAM runner requires the Cellpose 3.x `models.Cellpose`
API and uses its built-in `cyto3` model.

~~~bash
"$P310" -m venv "$ENVROOT/cellpose-legacy"
export CELLPOSE_LEGACY_PYTHON_BIN="$ENVROOT/cellpose-legacy/bin/python"
"$CELLPOSE_LEGACY_PYTHON_BIN" -m pip install -r docs/requirements-cellpose-legacy-python310.txt
"$CELLPOSE_LEGACY_PYTHON_BIN" -c 'from cellpose import models; print(models.Cellpose)'
~~~

On a later shell session restore ENVROOT, IM, SAM, CP, CELLSAM_PYTHON_BIN and R_LIBS_USER to the installed paths. Do not repeat installation over an existing run. Start with the [crop](../examples/core03/README.md).
