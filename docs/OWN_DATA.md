# Analyse your own images

After [installation](https://yt-pan.github.io/comet_website/installation.html), run these commands from the protocol directory. Each step uses your previous output. Choose a fresh analysis directory outside the input folder. Keep the raw images, masks and results in separate directories. For a complete example with included input files, see [Quickstart](https://yt-pan.github.io/comet_website/quickstart.html).

## Set up your study

The paths below illustrate one possible layout. Substitute your own filenames, channel numbers and marker names. All channel indices start at zero. This layout is an example for your data. The installation does not create `../study/`. Use a separate analysis for each staining panel, channel order and pixel spacing.

| Item | Example | What to change |
|---|---|---|
| Whole slide and coordinates | `../study/Slide_QC.ome.tif`, `../study/Slide_QC.csv` | The CSV filename supplies the slide identifier. See [core coordinates](https://yt-pan.github.io/comet_website/reference/input_data.html#define-core-coordinates). |
| Individual cores | `../analysis/01_input/Slide_QC/` | If you already have cores, use their directory in Steps 2 and 5. The parent folder supplies the slide identifier in Step 7. |
| Fluorescence channels | 0 Epithelial, 1 Membrane, 2 DNA, 3 Stromal, 4 Background | Read the OME channel names and indices from your images. Here DNA stains nuclei and Membrane outlines cells. Only the first four planes are used for tissue detection. |
| Signature matrix | `../study/signature.csv` | Define the phenotypes supported by your panel. Use column names from the Step 7 table. |
| Results | `../analysis/` | Use a separate result directory per study. Keep the slide folder name in the merged image path. |

Use channel-first multichannel OME-TIFFs with distinct channel names. Keep the same pixel grid for all images and masks. Check that each folder contains only the intended TIFFs. Use unique filename stems within each folder.

## Step 1. Extract cores from a slide

Skip this command if you have individual cores. Give each core a unique identifier beginning with a letter or digit and containing only letters, digits, underscores, periods or hyphens. The first coordinate pair is the row range and the second is the column range.

```bash
mamba run -p "$HOME/.cache/comet-tma/envs/images" python scripts/step01_dearray/scripts/dearray_pyometiff_v2.py \
  --slide_image_path ../study/Slide_QC.ome.tif \
  --dearray_coor_csv_path ../study/Slide_QC.csv \
  --output_dir ../analysis/01_input
```

## Step 2. Segment tissue

Select the fluorescence planes that show the tissue. Exclude background controls and label images. Review the outlines in `02_qc/` and confirm that the number of processed images matches your input.

```bash
mamba run -p "$HOME/.cache/comet-tma/envs/images" bash scripts/step02_tissue_segmentation/run_step02_tissue_segmentation.sh \
  --input_dir ../analysis/01_input/Slide_QC \
  --output_dir ../analysis/02_tissue/Slide_QC \
  --qc_dir ../analysis/02_qc \
  --tissue_channel_indices 0,1,2,3 --n_workers 1
```

## Step 3. Compare cell masks (optional)

If you already have a method in mind, skip to Step 4. The example below compares seeded watershed with external cell masks in `../study/other_masks/`. Each mask has the same filename as the corresponding core. To compare other methods, change `--methods` and supply the appropriate [model environments](https://yt-pan.github.io/comet_website/tutorials/segmentation.html). Omit `--precomputed` if you have no external masks.

```bash
mamba run -p "$HOME/.cache/comet-tma/envs/images" bash scripts/step03_cell_segmentation/run_step03_segmentation_benchmark.sh \
  --input-dir ../analysis/02_tissue/Slide_QC \
  --output-dir ../analysis/03_benchmark \
  --methods watershed,other --precomputed other=../study/other_masks \
  --nuclear-index 2 --support-index 1 --input-has-tissue-mask \
  --metrics none
```

Inspect the masks over the original channels. With independent reference labels, replace `--metrics none` with `--metrics ground_truth --ground-truth-dir ../study/reference`. For paired masks, see [reference-free assessment](https://yt-pan.github.io/comet_website/tutorials/segmentation.html#evaluate-paired-masks). Specify `--pixel-size` in µm per pixel for InstanSeg or CellSegmentationEvaluator. Use square pixels for these methods.

## Step 4. Segment the full dataset

The command below runs seeded watershed directly. If you completed Step 3, append `--reuse-from ../analysis/03_benchmark` and select `watershed` or `other` with `--final-method`. Use `auto` only when you have reference scores. Keep the same channel indices and pixel spacing. Supply the chosen model environment and weights to process any remaining images. For an external method evaluated on a subset, also pass `--precomputed other=../study/other_masks` to Step 4 and provide masks for all remaining images.

```bash
mamba run -p "$HOME/.cache/comet-tma/envs/images" bash scripts/step04_segmentation_benchmark/run_step04_cell_segmentation.sh \
  --input-dir ../analysis/02_tissue/Slide_QC \
  --output-dir ../analysis/04_cells \
  --nuclear-index 2 --support-index 1 --input-has-tissue-mask \
  --final-method watershed --metrics none
```

## Step 5. Merge the images and masks

Use the subdirectory for the method you selected. Choose one to three fluorescence channels for the overlays in blue, green and red order. Quote each name that contains spaces. For paired masks, also supply `--nucleus_mask_dir`. The merged image retains all original intensity channels.

```bash
mamba run -p "$HOME/.cache/comet-tma/envs/images" python scripts/step05_merge_channels/scripts/merge_channels_mirrored.py \
  --raw_core_dir ../analysis/01_input/Slide_QC \
  --tissue_dir ../analysis/02_tissue/Slide_QC \
  --cell_mask_dir ../analysis/04_cells/watershed \
  --output_dir ../analysis/05_merged/Slide_QC \
  --qc_dir ../analysis/05_qc \
  --overlay_channels DNA Membrane --n_workers 1
```

Without a mapping, no background subtraction is performed. If you have matched background channels, append `--dye_map_json ../study/dye_map.json` to Step 5 before running it. For example, `{"Epithelial": "Background"}` subtracts the Background plane from Epithelial and adds `Epithelial_bgsubv1`. Use registered images with comparable exposure and intensity units. Check the tissue and cell overlays in `05_qc/`.

## Step 6. Check background subtraction (optional)

Run this command only if you supplied a mapping in Step 5. Review the panels under `06_qc/qc_panels/` for loss of weak signal.

```bash
mamba run -p "$HOME/.cache/comet-tma/envs/images" python scripts/step06_background_qc/scripts/background_qc_panels.py \
  --input_dir ../analysis/05_merged/Slide_QC \
  --output_dir ../analysis/06_qc \
  --dye_map_json ../study/dye_map.json --n_workers 1
```

## Step 7. Measure all intensity channels

Use the slide folder containing the merged images. Use the same channel names across the images. If you have different panels, measure them separately. The table includes each measured cell, its centroid and the mean of the brightest half of its pixels in each intensity channel. Check `step07_feature_manifest.csv` for the list of measured channels in each image.

```bash
mamba run -p "$HOME/.cache/comet-tma/envs/images" python scripts/step07_single_cell_features/scripts/extract_single_cell_features.py \
  --input_dir ../analysis/05_merged/Slide_QC \
  --output_dir ../analysis/07_features \
  --aggregations top_50_mean --n_workers 1
```

## Step 8. Filter cells

Specify the marker columns to check for missing values. Here Epithelial and Stromal are the two phenotype markers. With background correction, replace Epithelial with Epithelial_bgsubv1 here and in the signature matrix. The filtered table retains the other measurements. To filter by size, inspect the area distribution and set `--min_area` and `--max_area` in pixels.

```bash
mamba run -p "$HOME/.cache/comet-tma/envs/images" python scripts/step08_cell_qc_normalization/scripts/cell_qc_normalize.py \
  --input_csv ../analysis/07_features/singlecell_top_50_mean.csv \
  --marker_columns Epithelial,Stromal --max_marker_missing_fraction 0 \
  --output_dir ../analysis/08_qc
```

## Steps 9–11. Fit CELESTA and export each core

Prepare a [signature matrix](https://yt-pan.github.io/comet_website/reference/input_data.html#match-the-marker-panel-to-the-tissue) for your measured panel. For example, the following two signatures illustrate the CSV format. Use phenotypes and marker combinations appropriate for your tissue.

```text
Cell_type,Lineage_level,Epithelial,Stromal
Epithelial cells,1_0_1,1,0
Stromal cells,1_0_2,0,1
```

Fit each core separately to avoid treating cells from different images as neighbours. Each fit requires more than five cells, finite coordinates and measurements, and variation in each signature marker. Inspect poorly separated or sparse marker distributions before interpreting a fit.

```bash
mamba run -p "$HOME/.cache/comet-tma/envs/images" python scripts/phenotype_cores.py \
  --cells ../analysis/08_qc/filtered_singlecell.csv \
  --signature ../study/signature.csv \
  --output ../analysis/phenotypes \
  --rscript "$HOME/.cache/comet-tma/envs/celesta/bin/Rscript"
```

Open `../analysis/phenotypes/cores.csv` to locate the results for each slide and core. If a fit fails, the command stops and reports the core. Check the list against the retained cores before combining results. Each directory contains the Step 9 measurements and signature, the Step 10 assignments and the Step 11 spatial tables. Check the number of exported cells against the number retained for that core. The coordinates are in local image pixels. Review the phenotypes over the original images before comparing cores.

For the individual commands used in Steps 9–11, see the [step-by-step example](https://yt-pan.github.io/comet_website/tutorials/pipeline_steps.html#step-9-prepare-the-celesta-input). See [Output files](https://yt-pan.github.io/comet_website/reference/outputs.html) for the table columns and coordinate conventions.
