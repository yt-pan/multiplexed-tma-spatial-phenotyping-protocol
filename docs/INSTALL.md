# Environment reconstruction for 1.0.0-rc.7

Run commands in Git Bash from the extracted Protocol directory. Use short, writable paths. Bash, curl, 64-bit Rscript 4.4.1, and 64-bit Python 3.13.7 and 3.10.16 must be available. For Python use the two base interpreter paths on your system in place of the first two variables. Keep the installed environments outside the release tree. All pip pins are for Windows x64. This revision was tested with Windows 11, an i5-13600K, 64 GB RAM and an RTX 4070. GPU inference requires a compatible NVIDIA driver. Confirm that the selected Python binaries report the intended versions. If using PowerShell to run replay.py, pass --bash "C:/Program Files/Git/bin/bash.exe" explicitly to avoid selecting WSL.

## Image analysis and checks

~~~bash
P313='C:/Python313/python.exe'
P310='C:/Python310/python.exe'
ENVROOT="$(cygpath -am ../comet-env)"
mkdir -p "$ENVROOT"
"$P313" -m venv "$ENVROOT/images"
export IM="$ENVROOT/images/Scripts/python.exe"
"$IM" -m pip install -r docs/requirements-images-windows-python313-resolved.txt
"$IM" -m pip check
"$IM" benchmark/offline.py
~~~

The optional transcript projection in benchmark/project_rna.py additionally uses pyarrow==20.0.0. The shorter requirements-images-tested.txt specifies direct dependencies at the tested versions. The resolved list also fixes transitive dependencies. For the manuscript’s commands activate the image environment with the following command.

~~~bash
source "$ENVROOT/images/Scripts/activate"
~~~

## R library and CELESTA

Use R 4.4.1 with the matching Windows toolchain (Rtools44 was present). The script downloads 51 Windows binary ZIPs and the CELESTA source, checks SHA-256 against R-sources.csv, installs to a **new** folder, and checks package versions against R-packages.csv. Allow about 130 MB for the downloads. Use an empty cache for a fresh installation. Archive URLs may change. Do not disable the checksum check if a download differs.

~~~bash
export R_LIBS_USER="$ENVROOT/R44"
"$IM" docs/install_r_windows.py "$R_LIBS_USER" --cache "$ENVROOT/R-cache"
Rscript -e 'print(.libPaths()); library(CELESTA); print(packageVersion("Rmixmod"))'
"$IM" tests/regression.py
~~~

The first library path should be the selected folder. Keep R_LIBS_USER set for replays and benchmarks. The tested CELESTA revision is e5e92ffcef5ccada8053c2e042f34c446b6b3565. The process-local wrapper in Step 10 depends on this implementation. It passes a fixed seed to Rmixmod, tries up to four consecutive alternatives only after a failed fit, and records the successful seeds. Do not interchange versions without rechecking the output.

## CellSAM

Use a dedicated Python 3.10.16 environment. The archived source revisions are pinned because the model package’s declared version does not uniquely identify it. Install dependencies separately to avoid an unpinned Git reference. If pip cache permissions prevent installation, set PIP_CACHE_DIR to a new writable folder under ENVROOT.

~~~bash
"$P310" -m venv "$ENVROOT/cellsam"
export CELLSAM_PYTHON_BIN="$ENVROOT/cellsam/Scripts/python.exe"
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
export CP="$ENVROOT/cpsam/Scripts/python.exe"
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
export CELLPOSE_LEGACY_PYTHON_BIN="$ENVROOT/cellpose-legacy/Scripts/python.exe"
"$CELLPOSE_LEGACY_PYTHON_BIN" -m pip install -r docs/requirements-cellpose-legacy-python310.txt
"$CELLPOSE_LEGACY_PYTHON_BIN" -c 'from cellpose import models; print(models.Cellpose)'
~~~

On a later shell session restore ENVROOT, IM, SAM, CP, CELLSAM_PYTHON_BIN and R_LIBS_USER to the installed paths. Do not repeat installation over an existing run. Start with the [crop](../examples/core03/README.md).
