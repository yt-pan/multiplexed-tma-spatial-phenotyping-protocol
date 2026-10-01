# Multiplexed TMA image processing and single-cell phenotyping

Process multiplexed tissue microarray OME-TIFF images through core extraction, tissue and cell segmentation, marker measurement, CELESTA phenotyping, and spatial-table export. The example uses the public COMET panel; other datasets require compatible image dimensions, channel mapping, core coordinates, and a reviewed phenotype signature.

## Files

```text
Protocol/
  README.md
  requirements.txt
  scripts/step01_dearray/ ... step11_scope_analysis/
  data/input/core_coordinates/
  data/input/celesta/
  data/input/metadata/
```

The repository contains code and small public-example inputs. Download images separately and generate outputs locally.

## Setup and input

Use Bash, Python, and R. Python 3.9 or later is required by the BooleanOptionalAction interface; choose a Python version supported by your CellSAM environment. Install the common Python dependencies with:

```bash
pip install -r requirements.txt
```

Install CellSAM separately in its supported model environment. Step 10 requires CELESTA and the R packages Rmixmod, spdep, ggplot2, reshape2, and zeallot. Follow the [CellSAM](https://github.com/vanvalenlab/cellSAM) and [CELESTA](https://github.com/plevritis-lab/CELESTA) installation instructions. The requirements file lists direct dependencies; it is not a model/environment lock. Activate the appropriate environment before each step. Shell entry points use `PYTHON_BIN` or `R_SCRIPT_BIN` when set, otherwise `python` or `Rscript`.

The [public COMET dataset](https://lunaphore.com/download-center-tma-downstream-analysis/) is described by [Navikas et al. (2024)](https://doi.org/10.1038/s41598-024-55387-w). Its distributed intensities have already undergone provider preprocessing. The whole slide contains 21 channels in CYX order (21 × 19,825 × 39,530), with a pixel size of 0.23 µm. The whole-slide file is approximately 45 GB; extraction requires memory beyond the compressed download size.

Run all following commands **from inside this Protocol directory**, using the same Bash session for shared variables. Place `TMA_downstream_analysis.ome.tiff` under `data/input/raw_slides/`:

```bash
mkdir -p data/input/raw_slides data/output
```

- `core_coordinates/TMA_downstream_analysis.csv`: `Core ID`, `x`, and `y`; coordinate ranges are zero-based raw-image pixels with excluded upper bounds. Rows with empty coordinates are skipped. A B1-only run can use a CSV containing only its row while retaining the same filename.
- `metadata/channel_metadata.csv`: zero-based channel indices and names from the public OME metadata; `image_metadata.json` gives dimensions and pixel size.
- `celesta/celesta_signature_matrix.csv`: the 16-class, 15-marker matrix used in the public example analysis. It is a protocol-specific adaptation for author-reviewed phenotyping, not independent ground truth or a universal cell-type classifier.
- `metadata/dye_map_none.json`: empty mapping used to disable additional background subtraction for this public panel.

Channel selection and the signature must be reviewed when using a different panel. All optional boolean flags below are enabled by their presence; do not pass a string such as `False`. For paired `--flag` / `--no-flag` options, use the appropriate form. Python entry points support `--help`; the R scripts use the parameters listed below and do not implement `--help`.

## 1. Extract TMA cores

Extract cores from the slide using the coordinate CSV. The CSV basename determines the slide output folder and filename prefix. The script reads the whole slide into memory; choose worker counts to fit the available memory.

```bash
SLIDE_ID=TMA_downstream_analysis

bash scripts/step01_dearray/run_step01_dearray.sh \
  --slide_image_path "data/input/raw_slides/${SLIDE_ID}.ome.tiff" \
  --dearray_coor_csv_path "data/input/core_coordinates/${SLIDE_ID}.csv" \
  --output_dir data/output/step01_dearray \
  --n_workers 16
```

Output: Core OME-TIFFs under `data/output/step01_dearray/TMA_downstream_analysis/`.

<details>
<summary>Parameters and defaults</summary>

| Parameter | Default | Meaning |
|---|---|---|
| `--slide_image_path` | `Required` | Path to the slide image file. |
| `--dearray_coor_csv_path` | `Required` | Path to the dearray coordinates CSV file. |
| `--output_dir` | `Required` | Directory to store the output files. |
| `--n_workers` | `-1` | Number of parallel workers. Default (-1) uses all available CPUs. |

</details>

## 2. Generate tissue masks

For the public panel, normalize each selected channel between its 1st and 99th percentiles and combine channels by RMS. Keep full-stack output for Step 3. Always supply a separate output directory to preserve the input files.

```bash
bash scripts/step02_tissue_segmentation/run_step02_tissue_segmentation.sh \
  --input_dir "data/output/step01_dearray/${SLIDE_ID}" \
  --output_dir "data/output/step02_tissue_segmentation/${SLIDE_ID}" \
  --qc_dir "data/output/step02_tissue_segmentation_qc/${SLIDE_ID}" \
  --use_all_channels_for_tissue \
  --tissue_percentile_low 1 \
  --tissue_percentile_high 99 \
  --tissue_channel_aggregation rms \
  --blur_threshold 0.005 \
  --max_tissue_fraction_sauvola 0.85 \
  --n_workers 15
```

Output: TIFFs with an appended tissue-mask channel, QC plots, and a summary CSV. These intermediate TIFFs do not preserve OME channel names; retain the original core images and channel map.

<details>
<summary>Parameters and defaults</summary>

| Parameter | Default | Meaning |
|---|---|---|
| `--input_dir` | `Required` | Root directory containing dearrayed core TIFF files. |
| `--output_dir` | `None` | Optional output root. If omitted, input TIFFs are overwritten with a new tissue-mask channel. |
| `--blur_threshold` | `0.005` | Threshold on normalized local texture variance: pixels below the threshold are selected as blur. Lower values select fewer pixels before mask cleanup. |
| `--max_tissue_fraction_sauvola` | `0.85` | Maximum allowed tissue fraction for Sauvola+Circle before it is rejected. |
| `--dapi_index` | `0` | Channel index used as DAPI for tissue-channel construction. |
| `--tritc_index` | `1` | Channel index used as TRITC for tissue-channel construction. |
| `--cy5_index` | `2` | Channel index used as Cy5 for tissue-channel construction. |
| `--use_all_channels_for_tissue` | `False` | Build the tissue channel from all selected channels after per-channel percentile normalization. |
| `--tissue_channel_indices` | `None` | Optional comma-separated channel indices for all-channel tissue mode. Default: all channels. |
| `--tissue_percentile_low` | `1.0` | Low percentile for per-channel normalization in all-channel tissue mode. |
| `--tissue_percentile_high` | `99.0` | High percentile for per-channel normalization in all-channel tissue mode. |
| `--tissue_channel_aggregation` | `rms` | How to combine normalized channels in all-channel tissue mode. Choices: `rms`, `mean`, `max`. |
| `--file_pattern` | `*.tif*` | TIFF filename glob pattern to process. |
| `--no_recursive` | `False` | Only process TIFF files directly inside input_dir. |
| `--standalone_mask_tiff` | `False` | With output_dir, save only mask TIFFs named *_tissue_mask.tiff instead of full channel stacks. |
| `--qc_dir` | `None` | Optional QC image output root. Defaults to output_dir/qc_images or input_dir/qc_images. |
| `--n_workers` | `-1` | Number of parallel workers. Default (-1) uses all available CPUs. |

</details>

## 3. Segment cells with CellSAM

Use DAPI at index 0 and CD45 at index 20 in the public panel. The final input channel is the tissue mask. CellSAM runs on its padded bounding box and restores the mask to core dimensions. CD45 is a support signal and is not a universal membrane marker.

```bash
bash scripts/step03_cell_segmentation/run_step03_cellsam.sh \
  --input_dir "data/output/step02_tissue_segmentation/${SLIDE_ID}" \
  --output_dir "data/output/step03_cell_segmentation/${SLIDE_ID}" \
  --nuclear_index 0 \
  --membrane_index 20 \
  --input_has_tissue_mask_channel \
  --use_tissue_mask_roi \
  --tissue_bbox_padding 64 \
  --cellsam_api cellsam_pipeline \
  --chunks 256 \
  --bbox_threshold 0.2 \
  --block_size 400 \
  --overlap 56 \
  --iou_depth 56 \
  --iou_threshold 0.5 \
  --num_cores 1
```

Output: Labeled `*_cellsam_mask.tiff` masks. `--num_cores` controls parallel files; use one process per GPU. The `--device` option is forwarded only to `segment_cellular_image`, not to the default `cellsam_pipeline` API.

<details>
<summary>Parameters and defaults</summary>

| Parameter | Default | Meaning |
|---|---|---|
| `--input_dir` | `Required` | Root directory containing tissue-segmented core TIFF files. |
| `--output_dir` | `Required` | Root directory for CellSAM mask outputs. |
| `--qc_dir` | `None` | Directory for run manifest and optional QC summaries. |
| `--file_pattern` | `*.tif*` | TIFF glob pattern to process. |
| `--no_recursive` | `False` | Only process TIFFs directly inside input_dir. |
| `--max_files` | `None` | Optional maximum number of files to process. |
| `--mask_suffix` | `cellsam_mask.tiff` | Suffix appended to input stem for output masks. |
| `--num_cores` | `1` | Number of files to process in parallel. Use 1 when running CellSAM on one GPU. |
| `--nuclear_index` | `0` | Nuclear channel index. |
| `--membrane_index` | `-2` | Membrane/marker channel index. Use -2 for Step 2 full-stack outputs with appended tissue mask. |
| `--nuclear_channel` | `` | Optional nuclear channel name if channel metadata are present. |
| `--membrane_channel` | `` | Optional membrane channel name if channel metadata are present. |
| `--input_has_tissue_mask_channel` / `--no-input_has_tissue_mask_channel` | `True` | Input stack contains a final tissue-mask channel appended by Step 2. |
| `--tissue_mask_index` | `-1` | Tissue-mask channel index when Step 2 appended the mask. |
| `--use_tissue_mask_roi` / `--no-use_tissue_mask_roi` | `True` | Restrict CellSAM input to the Step 2 tissue-mask bounding box and zero tissue-negative pixels. |
| `--tissue_bbox_padding` | `64` | Padding in pixels around the tissue-mask bounding box. |
| `--min_tissue_pixels` | `100` | Minimum tissue-positive pixels required to run CellSAM. |
| `--cellsam_api` | `cellsam_pipeline` | CellSAM API to call. Default preserves the original pipeline. Choices: `cellsam_pipeline`, `segment_cellular_image`. |
| `--chunks` | `256` | CellSAM pipeline chunk size. |
| `--model_path` | `None` | Optional CellSAM model path for cellsam_pipeline. |
| `--low_contrast_enhancement` | `False` | Enable CellSAM pipeline low-contrast enhancement. |
| `--swap_channels` | `False` | Swap channels during CellSAM pipeline processing. |
| `--use_wsi` / `--no-use_wsi` | `True` | Use CellSAM pipeline WSI mode. |
| `--gauge_cell_size` | `False` | Enable CellSAM pipeline cell-size gauging. |
| `--block_size` | `400` | CellSAM pipeline block size. |
| `--overlap` | `56` | CellSAM pipeline block overlap. |
| `--iou_depth` | `56` | CellSAM pipeline IoU depth. |
| `--iou_threshold` | `0.5` | CellSAM pipeline IoU threshold. |
| `--device` | `cuda` | Device passed to cellSAM.segment_cellular_image. |
| `--bbox_threshold` | `0.2` | CellSAM bounding-box threshold. |
| `--normalize` | `False` | Pass normalize=True to CellSAM. |
| `--postprocess` | `False` | Pass postprocess=True to CellSAM. |
| `--remove_boundaries` | `False` | Pass remove_boundaries=True to CellSAM. |
| `--fast` | `False` | Pass fast=True to CellSAM. |
| `--dry_run` | `False` | Validate discovery/channels/output paths without importing or running CellSAM. |

</details>

Optional mask validation:

```bash
python scripts/step03_cell_segmentation/scripts/validate_cellsam_masks.py \
  --mask_dir "data/output/step03_cell_segmentation/${SLIDE_ID}" \
  --image_dir "data/output/step02_tissue_segmentation/${SLIDE_ID}" \
  --output_dir "data/output/step03_mask_qc/${SLIDE_ID}"
```

<details>
<summary>Mask-validation parameters</summary>

| Parameter | Default | Meaning |
|---|---|---|
| `--mask_dir` | `Required` | Root directory containing Step 03 CellSAM masks. |
| `--image_dir` | `Required` | Mirrored Step 02 image directory used for CellSAM input. |
| `--output_dir` | `Required` | Output directory for validation tables and QC overlays. |
| `--mask_suffix` | `cellsam_mask.tiff` | Mask suffix generated by Step 03. |
| `--file_pattern` | `*.tif*` | Mask glob pattern. |
| `--max_files` | `None` | Optional validation limit. |
| `--max_overlays` | `12` | Maximum number of overlay PNGs to write. |

</details>

## 4. Inspect or compare supplied masks

Summarize cell count, area, and foreground coverage. Repeat `--mask_dir label=path` to compare existing mask sets. Binary foreground Dice/IoU requires `--reference_label`; masks to be compared must have matching relative filenames. This step does not run alternative segmentation models or CellSegmentationEvaluator.

```bash
bash scripts/step04_segmentation_benchmark/run_step04_segmentation_benchmark.sh \
  --mask_dir "cellsam=data/output/step03_cell_segmentation/${SLIDE_ID}" \
  --image_dir "data/output/step01_dearray/${SLIDE_ID}" \
  --output_dir "data/output/step04_segmentation_benchmark/${SLIDE_ID}"
```

Output: Segmentation summaries and QC plots. Overlay files also require matching image/mask stems; an absent overlay does not imply the summary failed.

<details>
<summary>Parameters and defaults</summary>

| Parameter | Default | Meaning |
|---|---|---|
| `--mask_dir` | `Required` | Mask set as label=path. May be repeated. |
| `--image_dir` | `None` | Optional mirrored image directory for overlay QC. |
| `--output_dir` | `Required` | Output directory for summary tables and plots. |
| `--reference_label` | `None` | Optional mask label to use as binary reference for Dice/IoU. |
| `--file_pattern` | `*.tif*` | Mask glob pattern. |
| `--max_files` | `None` | Optional per-method file limit. |
| `--overlay_channel` | `DAPI` | Image channel for overlays when OME metadata are available. |

</details>

## 5. Merge channels and masks

Combine original channels, tissue/cell masks, and boundary channels. For the public dataset, the supplied empty dye map disables additional subtraction. For a panel with matched background channels, pass a marker-to-background JSON map; subtraction is max(marker - background, 0), without exposure-time scaling.

```bash
bash scripts/step05_merge_channels/run_step05_merge_channels.sh \
  --raw_core_dir "data/output/step01_dearray/${SLIDE_ID}" \
  --tissue_dir "data/output/step02_tissue_segmentation/${SLIDE_ID}" \
  --cell_mask_dir "data/output/step03_cell_segmentation/${SLIDE_ID}" \
  --output_dir "data/output/step05_merge_channels/${SLIDE_ID}" \
  --qc_dir "data/output/step05_merge_channels_qc/${SLIDE_ID}" \
  --dye_map_json data/input/metadata/dye_map_none.json \
  --n_workers 1
```

Output: Augmented OME-TIFFs and QC summaries. Subtracted channel names end in `_bgsubv1`. Label values must fit the image output dtype; uint16 cannot represent cell IDs above 65,535.

<details>
<summary>Parameters and defaults</summary>

| Parameter | Default | Meaning |
|---|---|---|
| `--raw_core_dir` | `Required` | Root directory containing Step 1 raw per-core TIFFs. |
| `--tissue_dir` | `Required` | Root directory containing Step 2 outputs. |
| `--cell_mask_dir` | `Required` | Root directory containing Step 3 CellSAM mask TIFFs. |
| `--output_dir` | `Required` | Root directory for augmented OME-TIFF outputs. |
| `--qc_dir` | `None` | Root directory for overlay QC images and manifests. |
| `--dye_map_json` | `None` | Optional JSON mapping marker names to dye channels. |
| `--file_pattern` | `*.tif*` | Raw core TIFF glob pattern. |
| `--no_recursive` | `False` | Only process files directly under raw_core_dir. |
| `--max_files` | `None` | Optional maximum number of raw core files to process. |
| `--n_workers` | `0` | Number of workers. 0 means all allocated CPUs. |
| `--boundary_pixel_width` | `5` | Boundary width in pixels for masks and overlays. |
| `--tissue_mask_channel` | `tissue_mask` | Channel name for tissue mask in full-stack Step 2 TIFFs. |
| `--cell_mask_suffix` | `cellsam_mask.tiff` | Suffix for Step 3 cell mask files. |
| `--dry_run` | `False` | Validate file matching without writing augmented TIFFs. |

</details>

## 6. Inspect background subtraction when applicable

Skip this step for the public example, which has no matched dye-background channels. The command below is for a panel containing the specified markers, their matched backgrounds, and Step 5 subtraction outputs; adapt the marker list and dye map to that panel.

```bash
bash scripts/step06_background_qc/run_step06_background_qc.sh \
  --input_dir "data/output/step05_merge_channels/${SLIDE_ID}" \
  --output_dir "data/output/step06_background_qc/${SLIDE_ID}" \
  --markers "CD4,CD8a,CD20,CD68" \
  --dye_map_json scripts/step05_merge_channels/dye_map_default.json
```

Output: Per-marker QC panels and a background-QC manifest.

<details>
<summary>Parameters and defaults</summary>

| Parameter | Default | Meaning |
|---|---|---|
| `--input_dir` | `Required` | Step 05 augmented OME-TIFF root. |
| `--output_dir` | `Required` | Step 06 output root. |
| `--dye_map_json` | `None` | Optional marker-to-dye JSON. |
| `--markers` | `None` | Comma-separated marker subset. Default: all markers in dye map. |
| `--file_pattern` | `*.tif*` | Input TIFF glob. |
| `--max_files` | `None` | Optional file limit. |
| `--n_workers` | `0` | Worker count. 0 means all allocated CPUs. |
| `--sample_pixels` | `500000` | Maximum pixels sampled per histogram. |

</details>

## 7. Extract per-cell features

From this step onward, process one core at a time. The public panel uses direct channel names, so list its channels under `--dye_channels` and leave `--protein_channels` empty. Despite its name, the direct-reading option accepts any channel name. The protein option reads only `<marker>_bgsubv1` channels.

```bash
CORE_ID=B1

bash scripts/step07_single_cell_features/run_step07_single_cell_features.sh \
  --input_dir "data/output/step05_merge_channels/${SLIDE_ID}" \
  --file_pattern "${SLIDE_ID}_${CORE_ID}.tiff" \
  --output_dir "data/output/step07_single_cell_features/${SLIDE_ID}/${CORE_ID}" \
  --dye_channels "DAPI,FoxP3,CD68,aSMA,CD31,CD38,IDO-1,s100,CD11c,PD-L1,Ki67,CD8,PD-1,CD4,PanCK,CD3,CD20,CD16,HLA-DR,Vimentin,CD45" \
  --protein_channels "" \
  --n_workers 1
```

Output: Cell morphology, local centroid coordinates, marker aggregation tables, and BCV values. `singlecell_top_50_mean.csv` is used below. Inspect missing measurements before proceeding.

<details>
<summary>Parameters and defaults</summary>

| Parameter | Default | Meaning |
|---|---|---|
| `--input_dir` | `Required` | Step 05 augmented OME-TIFF root. |
| `--output_dir` | `Required` | Output directory for single-cell CSV files. |
| `--prefix` | `singlecell` | Output CSV prefix. |
| `--dye_channels` | `DAPI,TRITC,Cy5` | Comma-separated raw dye channels. |
| `--protein_channels` | `CD31,CD4,CD45RO,FOXP3,Ki67,CD86,GZMB,CD8a,CD11c,CD66b,CD74,CD11b,CD20,CD163,CD68,CD56,CD16,HLADR,CD21,CD45` | Comma-separated protein markers. |
| `--aggregations` | `sum,mean,median,top_50_mean,top_50_median,top_30_mean,top_30_median,top_70_mean,top_70_median` | Comma-separated aggregation names. |
| `--n_sectors` | `16` | Angular sectors used for BCV. |
| `--file_pattern` | `*.tif*` | Input TIFF glob. |
| `--max_files` | `None` | Optional file limit. |
| `--n_workers` | `0` | Worker count. 0 means all allocated CPUs. |

</details>

The default protein panel is `CD31, CD4, CD45RO, FOXP3, Ki67, CD86, GZMB, CD8a, CD11c, CD66b, CD74, CD11b, CD20, CD163, CD68, CD56, CD16, HLADR, CD21, CD45`; it is not the public example panel. Missing channel measurements remain missing. BCV uses 16 angular sectors by default; empty sectors contribute zero and a zero mean yields a missing value.

## 8. Filter cells and normalize markers

Retain cells with area 50–3,000 pixels and marker-missing fraction at most 0.5 for the public example. Save filtered measurements for CELESTA; log1p/z-score values are separate visualization outputs. This script does not perform clustering or scVI analysis.

```bash
bash scripts/step08_cell_qc_normalization/run_step08_cell_qc_normalization.sh \
  --input_csv "data/output/step07_single_cell_features/${SLIDE_ID}/${CORE_ID}/singlecell_top_50_mean.csv" \
  --output_dir "data/output/step08_cell_qc_normalization/${SLIDE_ID}/${CORE_ID}" \
  --marker_columns "DAPI,PanCK,PD-L1,Ki67,CD45,CD3,CD4,FoxP3,CD8,CD68,CD16,CD11c,HLA-DR,aSMA,CD31" \
  --min_area 50 \
  --max_area 3000 \
  --max_marker_missing_fraction 0.5 \
  --log1p \
  --zscore
```

Output: `filtered_singlecell.csv`, `normalized_marker_matrix.csv`, QC plots, and a summary JSON.

<details>
<summary>Parameters and defaults</summary>

| Parameter | Default | Meaning |
|---|---|---|
| `--input_csv` | `Required` | Selected Step 07 single-cell CSV. |
| `--output_dir` | `Required` | Step 08 output directory. |
| `--marker_columns` | `None` | Comma-separated marker columns. Default: numeric non-ID, non-BCV columns. |
| `--min_area` | `None` | Minimum cell area. If omitted, no lower area filter is applied. |
| `--max_area` | `None` | Maximum cell area. If omitted, no upper area filter is applied. |
| `--max_marker_missing_fraction` | `0.5` | Maximum allowed missing marker fraction per cell. |
| `--log1p` | `False` | Apply log1p before z-score normalization. |
| `--zscore` | `False` | Write z-scored marker matrix. |

</details>

## 9. Prepare CELESTA input

Use the filtered, unnormalized marker measurements. The signature has one row per cell type; the first columns are `Cell_type` and `Lineage_level`, followed by markers encoded as 1, 0, or NA. Names must match the feature columns. Check the marker report and numerical values: missing values in included columns are filled with `--fill_missing`.

```bash
bash scripts/step09_prepare_celesta/run_step09_prepare_celesta.sh \
  --singlecell_csv "data/output/step08_cell_qc_normalization/${SLIDE_ID}/${CORE_ID}/filtered_singlecell.csv" \
  --signature_matrix data/input/celesta/celesta_signature_matrix.csv \
  --output_dir "data/output/step09_prepare_celesta/${SLIDE_ID}/${CORE_ID}"
```

Output: `celesta_input.csv`, `celesta_signature_matrix.csv`, and `marker_match_report.csv`. The default prefix is `celesta`.

<details>
<summary>Parameters and defaults</summary>

| Parameter | Default | Meaning |
|---|---|---|
| `--singlecell_csv` | `Required` | Selected Step 07 or Step 08 single-cell table. |
| `--signature_matrix` | `Required` | CELESTA marker signature matrix CSV. |
| `--output_dir` | `Required` | Step 09 output directory. |
| `--marker_columns` | `None` | Optional comma-separated marker columns. Default: signature markers present in table. |
| `--cell_id_col` | `None` | Cell identifier column. Default: unique_cell_id if available, else cell_id. |
| `--prefix` | `celesta` | Output prefix. |
| `--fill_missing` | `0.0` | Value used for missing marker measurements. |

</details>

## 10. Assign phenotypes with CELESTA

Run CELESTA separately for each core to avoid mixing local spatial coordinates. The public example does not use the optional FilterCells stage. Keep unassigned cells as an explicit category.

```bash
Rscript scripts/step10_celesta/run_celesta.R \
  --input_table "data/output/step09_prepare_celesta/${SLIDE_ID}/${CORE_ID}/celesta_input.csv" \
  --signature_matrix "data/output/step09_prepare_celesta/${SLIDE_ID}/${CORE_ID}/celesta_signature_matrix.csv" \
  --output_dir "data/output/step10_celesta/${SLIDE_ID}/${CORE_ID}" \
  --project_title "${SLIDE_ID}_${CORE_ID}" \
  --max_iteration 10 \
  --cell_change_threshold 0.01
```

Output: `celesta_cell_assignments.csv` and a project-specific assignment table; optional diagnostic plots are available with `--make_plots`.

<details>
<summary>Parameters and defaults</summary>

| Parameter | Default | Meaning |
|---|---|---|
| `--input_table` | Required | Cell-by-marker input CSV; first column contains cell IDs, with X/Y coordinates among the remaining columns. |
| `--signature_matrix` | Required | Cell-type-by-marker signature CSV. |
| `--output_dir` | Required | Output directory. |
| `--project_title` | `celesta_run` | Prefix for project-specific outputs. |
| `--max_iteration` | `10` | Maximum AssignCells iterations. |
| `--cell_change_threshold` | `0.01` | AssignCells stopping threshold. |
| `--run_filter` | Off | Run FilterCells before assignment. |
| `--high_marker_threshold` | `0.9` | FilterCells high threshold; used only with `--run_filter`. |
| `--low_marker_threshold` | `0.4` | FilterCells low threshold; used only with `--run_filter`. |
| `--make_plots` | Off | Request CELESTA diagnostic plots. |

</details>

## 11. Export phenotype and coordinate tables

Add a unique slide–core image identifier to a copy of the filtered table, then join it to the assignments. This step only exports tables; it does not execute SCOPE or another spatial-analysis method.

```bash
FEATURE_CSV="data/output/step08_cell_qc_normalization/${SLIDE_ID}/${CORE_ID}/filtered_singlecell.csv"
EXPORT_FEATURE_CSV="data/output/step08_cell_qc_normalization/${SLIDE_ID}/${CORE_ID}/filtered_singlecell_with_image_id.csv"

python - "$FEATURE_CSV" "$EXPORT_FEATURE_CSV" <<'PY'
import sys
import pandas as pd
cells = pd.read_csv(sys.argv[1])
assert cells["unique_cell_id"].notna().all()
assert cells["unique_cell_id"].is_unique
assert cells[["slide_id", "core_id"]].notna().all().all()
cells["unique_core_id"] = cells["slide_id"].astype(str) + "_" + cells["core_id"].astype(str)
cells.to_csv(sys.argv[2], index=False)
PY

Rscript scripts/step11_scope_analysis/prepare_scope_input.R \
  --cell_assignment_csv "data/output/step10_celesta/${SLIDE_ID}/${CORE_ID}/celesta_cell_assignments.csv" \
  --singlecell_csv "$EXPORT_FEATURE_CSV" \
  --output_dir "data/output/step11_scope_analysis/${SLIDE_ID}/${CORE_ID}" \
  --assignment_cell_id_col cell_id \
  --feature_cell_id_col unique_cell_id \
  --image_col unique_core_id \
  --phenotype_col "Final cell type" \
  --x_col centroid_x \
  --y_col centroid_y
```

Output: `scope_input.csv` with `ImageID, CellID, Celltype, X, Y` and a separate table retaining feature metadata. Coordinates are local pixels. The join drops unmatched/incomplete rows; verify cell counts and ID uniqueness.

<details>
<summary>Parameters and defaults</summary>

| Parameter | Default | Meaning |
|---|---|---|
| `--cell_assignment_csv` | Required | CELESTA assignment table. |
| `--singlecell_csv` | Required | Feature table with IDs and coordinates. |
| `--output_dir` | Required | Export directory. |
| `--metadata_csv` | None | Optional sample table copied to output; not automatically joined. |
| `--assignment_cell_id_col` | Auto | First of `cell_id`, `unique_cell_id`, `CellID`. |
| `--feature_cell_id_col` | Auto | First of `unique_cell_id`, `cell_id`, `CellID`. |
| `--phenotype_col` | Auto | First of `final_cell_type`, `final_cell_type_assignment`, `cell_type`, `Celltype`, `phenotype`; otherwise the last assignment column. Explicitly select `Final cell type` for this example. |
| `--x_col` | Auto | First of `X`, `x`, `centroid_x`, `global_x`. |
| `--y_col` | Auto | First of `Y`, `y`, `centroid_y`, `global_y`. |
| `--image_col` | Auto | First of `ImageID`, `image_id`, `unique_core_id`, `core_id`, `slide_id`; if unavailable, `example_image`. Supply a unique slide–core identifier for multiple images. |

</details>

## Method references

- CellSAM: [Marks et al., Nature Methods (2025)](https://doi.org/10.1038/s41592-025-02879-w).
- CELESTA: [Zhang et al., Nature Methods (2022)](https://doi.org/10.1038/s41592-022-01498-z).
- Public COMET dataset: [Navikas et al., Scientific Reports (2024)](https://doi.org/10.1038/s41598-024-55387-w).

Record software versions and CellSAM model settings with each analysis. Source datasets and third-party software retain their own terms and attribution requirements.
