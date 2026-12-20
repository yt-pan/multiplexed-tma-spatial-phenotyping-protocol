# Selective installation for segmentation methods

This guide is for users who want to compare several segmentation backends. Run
it from the extracted `Protocol` directory in Bash. Mamba creates one isolated
prefix for each method and the selector installs only the methods requested by
the user. Model weights remain under the upstream providers' terms.

## Choose the environments

Set a user-owned root once. The same root is used by the benchmark commands.

```bash
export COMET_TMA_ENV_ROOT="${COMET_TMA_ENV_ROOT:-$HOME/.cache/comet-tma/envs}"
mkdir -p "$COMET_TMA_ENV_ROOT"
```

The selector accepts the following method IDs.

| Method ID | Environment prefix | Recorded package or model | Weight behavior |
|---|---|---|---|
| `cellsam` | `cellsam` | CellSAM source `b7ece01...` | Supply the v1.1 checkpoint |
| `cellpose-sam` | `cellpose-sam` | `cellpose==4.0.2`, `cpsam` | Downloaded on first use |
| `cellpose` | `cellpose-legacy` | `cellpose==3.1.1.1`, `cyto3` | Downloaded on first use |
| `stardist` | `stardist` | `numpy<2`, `tensorflow==2.15.1`, `stardist==0.9.1` | `2D_versatile_fluo` on first use |
| `mediar` | `mediar` | MEDIAR source commit `0c936141...` | Supply the recorded model files |
| `instanseg` | `instanseg` | `instanseg-torch==0.1.2` | Selected model on first use |
| `evaluator` | `cellsegmentationevaluator` | `CellSegmentationEvaluator==1.5.17` | No weights |
| `cellotype` | official environment | CelloType with Detectron2 and MaskDINO | Select and download a checkpoint |

The complete versions, source revisions, checkpoint names and hashes are in
[`segmentation_methods.json`](segmentation_methods.json).

## Install selected methods with Mamba

```bash
bash scripts/install_segmentation_envs.sh \
  --manager mamba \
  --env-root "$COMET_TMA_ENV_ROOT" \
  --methods cellpose-sam,cellpose,stardist,mediar,instanseg,evaluator
```

Install every package-managed method with the following command.

```bash
bash scripts/install_segmentation_envs.sh \
  --manager mamba \
  --env-root "$COMET_TMA_ENV_ROOT" \
  --methods all
```

The selector creates the Python executable at
`$COMET_TMA_ENV_ROOT/<method>/bin/python`. It checks every external command and
stops on an installation failure. Use `--manager venv` when Mamba is not
available. The same method-specific requirements are then installed in Python
3.10 virtual environments.

## MEDIAR

MEDIAR is installed from its public source repository because it is not a PyPI
distribution. The selector checks out the pinned source commit. A retained
checkout can be supplied explicitly.

```bash
bash scripts/install_segmentation_envs.sh \
  --manager mamba \
  --env-root "$COMET_TMA_ENV_ROOT" \
  --methods mediar \
  --mediar-source "$HOME/software/mediar-napari"
```

The checkout must be at commit
`0c936141292f76b54cfec9936b8936814b055029`. Keep the supplied `main_model.pth`
and `sub_model.pth` files and record their hashes in the output provenance.

## CelloType

CelloType's official inference environment has a different dependency stack.
The selector can download and verify public checkpoints without installing
Detectron2 or MaskDINO.

```bash
bash scripts/install_segmentation_envs.sh \
  --manager mamba \
  --env-root "$COMET_TMA_ENV_ROOT" \
  --methods cellotype \
  --cellotype-python python3.8 \
  --download-cellotype \
  --cellotype-files tissuenet_model_0019999.pth
```

The official downloader can also be used directly.

```bash
git clone https://github.com/maxpmx/CelloType.git
cd CelloType
python download.py --list
python download.py tissuenet_model_0019999.pth
```

Other public checkpoints include `crc_model_0005999.pth`,
`xenium_model_0001499.pth` and `cellpose_model_0001999.pth`. Select a checkpoint
whose training data, input channels and output class vocabulary match the
analysis. A downloaded checkpoint alone does not make an arbitrary panel a
valid CelloType input. Use `--method-command` or `--precomputed` and retain the
channel mapping, checkpoint hash and output mask in `segmentation_provenance.json`.

## Run the benchmark

The benchmark accepts any subset of the installed methods. It can run on a
sample or the complete input directory. The example below requests every
registered backend and continues when an optional backend has not been
configured.

```bash
bash scripts/step03_cell_segmentation/run_step03_segmentation_benchmark.sh \
  --input-dir ../run/02_tissue/Slide \
  --output-dir ../run/03_benchmark \
  --methods all \
  --sample-fraction 0.10 \
  --ground-truth-dir ../annotations \
  --metrics both \
  --method-python cellsam="$COMET_TMA_ENV_ROOT/cellsam/bin/python" \
  --method-python cellpose_sam="$COMET_TMA_ENV_ROOT/cellpose-sam/bin/python" \
  --method-python cellpose="$COMET_TMA_ENV_ROOT/cellpose-legacy/bin/python" \
  --method-python stardist="$COMET_TMA_ENV_ROOT/stardist/bin/python" \
  --evaluator-python "$COMET_TMA_ENV_ROOT/cellsegmentationevaluator/bin/python" \
  --continue-on-error
```

For a complete run, omit `--sample-fraction`. If no ground-truth directory is
available, use `--metrics cse` and provide `--evaluator-python`. If ground truth
is available, `--metrics both` writes both annotation-based and reference-free
metrics. `--nucleus-mask-dir` adds paired nucleus masks to the evaluator call.

## Metrics written for every method

`metrics.csv` is long-format. Each successful method and input contributes a
row for each requested metric source.

| Metric group | Columns or fields | When it is produced |
|---|---|---|
| Instance matching | `precision`, `recall`, `f1`, `mean_iou` | Ground-truth labels are supplied |
| Boundary and region overlap | `pq`, `dice`, `foreground_iou` | Ground-truth labels are supplied |
| Error structure | `split_ref`, `merged_pred`, `tp`, `fp`, `fn` | Ground-truth labels are supplied |
| Reference-free evaluation | All scalar fields returned by `CellSegmentationEvaluator` | `--metrics cse` or `--metrics both` |
| Run accounting | `method`, `relative_path`, `metric_source`, `metric_status` | Every requested method |

A failed optional backend is retained as a row in
`segmentation_manifest.csv` with `status=failed`. It must not be interpreted
as a low score. The provenance file records the selected methods, interpreters,
checkpoints and source hashes.

## Frozen public comparison

The release includes a six-field COMET breast comparison with 1,434 annotated
cells. These are the precomputed public masks and all metrics retained for the
frozen comparison.

| Method | Precision | Recall | Instance F1 | Panoptic quality | Foreground Dice |
|---|---:|---:|---:|---:|---:|
| CellSAM-CD45 | 0.460 | 0.696 | 0.554 | 0.368 | 0.761 |
| CellSAM-CK | 0.473 | 0.748 | 0.579 | 0.398 | 0.817 |
| CellSAM-ECAD | 0.451 | 0.727 | 0.557 | 0.379 | 0.823 |
| CellSAM-zero | 0.461 | 0.694 | 0.554 | 0.369 | 0.765 |
| Cellpose-SAM | 0.584 | 0.662 | 0.621 | 0.416 | 0.729 |
| Seeded watershed | 0.396 | 0.438 | 0.416 | 0.271 | 0.764 |

![Pooled COMET breast segmentation metrics](figures/segmentation_benchmark_metrics.png)

These frozen rows cover the public masks distributed with the comparison. The
other registered methods receive the same metric columns when the user runs
them on selected inputs through Step 3.

Expected summary shape

```json
{
  "mode": "benchmark",
  "methods": ["cellsam", "cellpose_sam", "cellpose", "stardist", "mediar", "instanseg", "cellotype", "watershed"],
  "rows": "number of inputs multiplied by number of methods",
  "ok": "successful masks",
  "failed": "optional backends that were unavailable",
  "metrics": "number of metric rows",
  "coverage": "partial or full"
}
```

## Step 4 and reuse

Step 4 uses a selected final method. A complete Step 3 run can be reused
without recomputing its masks. A partial Step 3 run is used where available and
Step 4 computes the missing inputs.

```bash
bash scripts/step04_segmentation_benchmark/run_step04_cell_segmentation.sh \
  --input-dir ../run/02_tissue/Slide \
  --output-dir ../run/04_cells \
  --final-method cellsam \
  --reuse-from ../run/03_benchmark \
  --method-python cellsam="$COMET_TMA_ENV_ROOT/cellsam/bin/python" \
  --checkpoint "$HOME/.cellsam_assets/cellsam_base_v1.1.pt"
```

Inspect `segmentation_manifest.csv` before Step 5. Rows with
`backend_status=reused_from_step03` came from a matching complete benchmark
mask. The source and mask SHA-256 values document the handoff.
