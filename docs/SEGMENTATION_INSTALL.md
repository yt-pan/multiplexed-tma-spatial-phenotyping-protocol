# Cell segmentation comparison and mask files

This guide compares the available cell-segmentation methods after Step 2 has
created tissue-selected images. It also describes the label files accepted by
Steps 3–5 and by `CellSegmentationEvaluator`.

## Available methods

| Method ID | Environment | Recorded model or source | Nuclear mask from the method |
|---|---|---|---|
| `cellsam` | `cellsam` | CellSAM source `362a8e5...`, v1.2 `cellsam_general.pt` or `cellsam_extra.pt` | No |
| `cellpose-sam` | `cellpose-sam` | `cellpose==4.0.2`, `cpsam` | No |
| `cellpose` | `cellpose-legacy` | `cellpose==3.1.1.1`, `cyto3` | No |
| `stardist` | `stardist` | `stardist==0.9.1`, `2D_versatile_fluo` | No |
| `mediar` | `mediar` | MEDIAR source commit `0c936141...` | No |
| `instanseg` | `instanseg` | `instanseg-torch==0.1.2`, `fluorescence_nuclei_and_cells` | Yes, cells and nuclei |
| `watershed` | image environment | Protocol baseline using scikit-image | No |
| `evaluator` | `cellsegmentationevaluator` | `CellSegmentationEvaluator==1.5.17` | Evaluation only |

The full source revisions, model names and checkpoint hashes are in
[`segmentation_methods.json`](segmentation_methods.json).

## Install selected methods with Mamba

```bash
export COMET_TMA_ENV_ROOT="${COMET_TMA_ENV_ROOT:-$HOME/.cache/comet-tma/envs}"
mkdir -p "$COMET_TMA_ENV_ROOT"

bash scripts/install_segmentation_envs.sh \
  --manager mamba \
  --env-root "$COMET_TMA_ENV_ROOT" \
  --methods cellsam,cellpose-sam,cellpose,stardist,mediar,instanseg,evaluator
```

To install all seven segmentation methods and the evaluator, use
`--methods all`.

```bash
bash scripts/install_segmentation_envs.sh \
  --manager mamba \
  --env-root "$COMET_TMA_ENV_ROOT" \
  --methods all
```

The selector creates one environment per method. It does not download model weights
unless the upstream package downloads a model on first use. The CellSAM,
MEDIAR and checkpoint paths used for inference must be supplied explicitly and
are recorded in `segmentation_provenance.json`.

## Input channels

The workflow passes two image channels to the methods. Set `--nuclear-index`
to the DAPI or nuclear channel and `--support-index` to the membrane or marker
channel in the original Step 2 image. The indices are zero-based and are
checked against the image shape. Keep the original channel metadata with the
run so that the selected channels can be reviewed.

For example, this command uses the first channel as nuclear signal and the
second channel as the support signal.

```bash
--nuclear-index 0 \
--support-index 1
```

## Cell and nuclear label files

A label file is a two-dimensional integer TIFF. Background is `0`, and each
object has one positive integer label. A cell label image and its nuclear label
image must have the same shape and coordinate system.

Step 3 writes the following files for each method and input.

```text
03_benchmark/<method>/<relative-input-path>/<stem>_<method>_mask.tiff
03_benchmark/<method>/<relative-input-path>/<stem>_<method>_nucleus_mask.tiff
```

The nuclear file is written automatically for InstanSeg when the
`fluorescence_nuclei_and_cells` model is used. The other methods write the
whole-cell result only. Their `segmentation_manifest.csv` row records
`mask_pair_status=missing` until a nuclear label image is supplied.

External results can be used without changing the pipeline code. Put the
whole-cell labels in a directory with the same relative layout as the input,
then provide the method directory. The name before `=` is a user-defined method
ID such as `napari_manual`, `my_model_v2` or `external_labels`. It is used only
to label output folders, filenames and provenance records. It does not select
or invoke CellSAM or another built-in model. Provide matching nuclear labels
with `--precomputed-nucleus` when they are available.

```bash
bash scripts/step03_cell_segmentation/run_step03_segmentation_benchmark.sh \
  --input-dir ../run/02_tissue/Slide \
  --output-dir ../run/03_benchmark \
  --methods napari_manual \
  --precomputed napari_manual=$HOME/results/napari_manual/cell_masks \
  --precomputed-nucleus napari_manual=$HOME/results/napari_manual/nucleus_masks \
  --metrics ground_truth \
  --ground-truth-dir ../annotations
```

An external command can create both files by using the `{output}` and
`{nucleus_output}` placeholders in `--method-command`. The name before `=` is
again user-defined, for example `my_model_v2`. The command must write integer
TIFF label images with the same shape as the source image.

After a benchmark, an external result can be selected for Step 4 with the same
ID. This copies the labelled mask into the standard Step 4 layout and passes it
to Step 5 and the downstream marker-analysis steps.

```bash
bash scripts/step04_segmentation_benchmark/run_step04_cell_segmentation.sh \
  --input-dir ../run/02_tissue/Slide \
  --output-dir ../run/04_cells \
  --final-method napari_manual \
  --reuse-from ../run/03_benchmark \
  --metrics none
```

## CellSegmentationEvaluator requirements

`CellSegmentationEvaluator` requires a pair of labels for every input. The
pair consists of a whole-cell label image and a nuclear label image. The
workflow no longer substitutes the cell mask for the nuclear mask.

There are two supported ways to provide the pair.

- InstanSeg writes both files automatically.
- For another method, use `--nucleus-mask-dir` with a directory of matching
  nuclear label images, or use `--precomputed-nucleus` when the method result
  is supplied as a precomputed directory.

Ground-truth metrics such as precision, recall, F1, mean IoU, panoptic quality,
Dice and foreground IoU only require the cell label image and a ground-truth
cell label image. Use `--metrics ground_truth` when no nuclear pair is
available. Use `--metrics both` when both annotation labels and the paired
nuclear masks are available.

## Run the cell-segmentation comparison

This command compares all seven methods on the selected inputs. It computes
annotation-based metrics and uses the recorded environments for the methods.
The CellSegmentationEvaluator metrics require a matching nuclear-label
directory for methods that do not generate one.

```bash
bash scripts/step03_cell_segmentation/run_step03_segmentation_benchmark.sh \
  --input-dir ../run/02_tissue/Slide \
  --output-dir ../run/03_benchmark \
  --methods all \
  --ground-truth-dir ../annotations \
  --metrics both \
  --nuclear-index 0 \
  --support-index 1 \
  --method-python cellsam="$COMET_TMA_ENV_ROOT/cellsam/bin/python" \
  --method-python cellpose_sam="$COMET_TMA_ENV_ROOT/cellpose/bin/python" \
  --method-python cellpose="$COMET_TMA_ENV_ROOT/cellpose-legacy/bin/python" \
  --method-python stardist="$COMET_TMA_ENV_ROOT/stardist/bin/python" \
  --method-python mediar="$COMET_TMA_ENV_ROOT/mediar/bin/python" \
  --method-python instanseg="$COMET_TMA_ENV_ROOT/instanseg/bin/python" \
  --evaluator-python "$COMET_TMA_ENV_ROOT/cellsegmentationevaluator/bin/python" \
  --nucleus-mask-dir ../nucleus_labels \
  --checkpoint "$HOME/.deepcell/models/cellsam_v1.2/cellsam_general.pt" \
  --continue-on-error
```

This command uses all inputs. If no ground-truth labels are
available, use `--metrics cse`. Rows without a nuclear pair are marked as
failed for evaluator metrics and remain visible in `metrics.csv` and
`segmentation_manifest.csv`.

## Metrics written for each method

The annotation-based metrics are written when a ground-truth cell label image
is supplied.

| Metric group | Columns |
|---|---|
| Detection | `precision`, `recall`, `f1` |
| Instance overlap | `mean_iou`, `pq` |
| Foreground overlap | `dice`, `foreground_iou`, `intersection`, `area_sum` |
| Error counts | `tp`, `fp`, `fn`, `split_ref`, `merged_pred` |
| Evaluator output | All scalar fields returned by `CellSegmentationEvaluator` |
| Run records | `method`, `relative_path`, `mask_pair_status`, `source_sha256`, `mask_sha256` |

## Published COMET breast comparison

The release includes three public breast fields with 1,434 annotated cells.
Every method was run on the same nuclear channel and the same CD45 channel.
CD45 is the common surface-marker channel in these public COMET fields. The
chart groups the results by metric and uses a separate bar for each method. It
includes precision, recall, instance F1, mean IoU, panoptic quality,
foreground Dice and foreground IoU.

![Pooled COMET breast cell-segmentation metrics](figures/segmentation_benchmark_metrics.png)

| Method | Precision | Recall | Instance F1 | Mean IoU | Panoptic quality | Foreground Dice | Foreground IoU |
|---|---:|---:|---:|---:|---:|---:|---:|
| Cellpose-SAM | 0.568 | 0.654 | 0.608 | 0.665 | 0.405 | 0.729 | 0.577 |
| InstanSeg | 0.527 | 0.692 | 0.594 | 0.667 | 0.396 | 0.732 | 0.578 |
| CellSAM | 0.474 | 0.682 | 0.558 | 0.663 | 0.370 | 0.748 | 0.598 |
| MEDIAR | 0.627 | 0.358 | 0.451 | 0.670 | 0.303 | 0.597 | 0.427 |
| StarDist | 0.367 | 0.453 | 0.405 | 0.626 | 0.254 | 0.643 | 0.475 |
| Cellpose | 0.537 | 0.210 | 0.289 | 0.639 | 0.183 | 0.403 | 0.259 |
| Seeded watershed | 0.250 | 0.279 | 0.262 | 0.628 | 0.165 | 0.631 | 0.463 |

The corresponding label images, run manifests and method-specific provenance
are retained under `benchmark/results/methods_cd45/`. The supplementary marker-variant table
remains under `benchmark/results/supplementary/`.

## Step 4 and Step 5

Step 4 selects one whole-cell mask for every input. If Step 3 produced a
complete result, Step 4 can reuse it. If Step 3 covered only part of the data,
Step 4 computes the missing inputs. A paired nuclear mask is reused when it is
present.

```bash
bash scripts/step04_segmentation_benchmark/run_step04_cell_segmentation.sh \
  --input-dir ../run/02_tissue/Slide \
  --output-dir ../run/04_cells \
  --final-method instanseg \
  --reuse-from ../run/03_benchmark \
  --method-python instanseg="$COMET_TMA_ENV_ROOT/instanseg/bin/python" \
  --nuclear-index 0 \
  --support-index 1
```

Step 4 writes

```text
04_cells/<method>/<relative-input-path>/<stem>_<method>_cell_mask.tiff
04_cells/<method>/<relative-input-path>/<stem>_<method>_nucleus_mask.tiff
```

Step 5 accepts the whole-cell directory with `--cell_mask_dir` and the
optional nuclear directory with `--nucleus_mask_dir`. When the nuclear directory is supplied, the merged OME-TIFF contains `nucleus_mask`,
`nucleus_boundary`, `cell_mask` and `cell_boundary` channels. Step 7 reads the
channel named `cell_mask` and automatically measures every other non-mask,
non-boundary intensity channel unless an explicit channel subset is supplied.

```bash
bash scripts/step05_merge_channels/run_step05_merge_channels.sh \
  --raw_core_dir ../run/01_input/Slide \
  --tissue_dir ../run/02_tissue/Slide \
  --cell_mask_dir ../run/04_cells/instanseg \
  --nucleus_mask_dir ../run/04_cells/instanseg \
  --output_dir ../run/05_merged/Slide
```

Every mask handed to Step 3, Step 4 or Step 5 must be a two-dimensional
integer TIFF with background `0`, positive object labels, the same dimensions
as the source image and the same coordinate origin. The manifest and QC files
record the source paths and SHA-256 values.
