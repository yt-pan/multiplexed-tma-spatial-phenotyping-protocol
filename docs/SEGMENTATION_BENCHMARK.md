# Cell segmentation comparison

Use Step 3 to compare cell segmentation methods on the same images. Choose a method for Step 4 and apply it to all fields. If you have already chosen a method, go straight to [Step 4](https://yt-pan.github.io/comet_website/tutorials/own_data.html#step-4-segment-the-full-dataset). See [Installation](https://yt-pan.github.io/comet_website/installation.html) for the environments and model weights.

## Choose an assessment

- **With annotated cell boundaries**, compare instance F1, matched IoU and foreground overlap. Select a method using representative fields and check it on separate images if possible. See the [annotated breast example](#comet-breast-with-reference-labels).
- **Without annotated boundaries**, inspect overlaid masks for missed, split and merged cells. CellSegmentationEvaluator can assess paired nuclear and whole-cell masks using the fluorescence image. Choose a method manually. See the [tonsil example](#core03-without-reference-labels).
- **With existing predictions**, [import external masks](#use-external-masks) for comparison or use them directly for measurement.

For a comparison on your own images, see [Steps 3 and 4](https://yt-pan.github.io/comet_website/tutorials/own_data.html#step-3-compare-cell-masks-optional). To compare a subset of fields, use `--sample-size` or `--sample-fraction` in Step 3. In Step 4, give `--reuse-from` the Step 3 directory, specify the full image directory and keep the same channel and model settings. Step 4 reuses matching masks and processes the remaining fields.

## Which masks does each method produce?

| Method | Model or implementation | Output used for measurement |
|---|---|---|
| CellSAM | v1.2, `cellsam_general.pt` | Cell labels |
| Cellpose-SAM | 4.0.2, `cpsam` | Cell labels |
| Cellpose | 3.1.1.1, `cyto3` | Cell labels |
| StarDist | 0.9.1, `2D_versatile_fluo` | Nuclear instances used as cell proxies |
| MEDIAR | Source revision `0c936141`, both weights | Cell labels |
| InstanSeg | 0.1.2, fluorescence model 0.1.1 | Cell and nuclear labels |
| Seeded watershed | scikit-image | Instances defined by nuclear staining and separated using marker contrast |

Set `--nuclear-index` to the nuclear stain and `--support-index` to a channel that highlights the cells of interest. StarDist predicts nuclei from the nuclear channel alone. The other methods also use the selected marker. CellSAM receives a blank plane, the nuclear signal and the marker. MEDIAR and InstanSeg receive the nuclear signal and two copies of the marker plane. The repeated plane supplies the required number of channels. For InstanSeg and CellSegmentationEvaluator, set `--pixel-size` to the acquisition spacing in µm per pixel.

The two COMET examples below use CD45 as the second signal and 0.28 µm per pixel. CD45 highlights leukocytes and may provide little contrast around epithelial or stromal cells. The source revisions and model checksums are in `docs/segmentation_methods.json`.

## Core03 without reference labels

Use the Core03 image in `../crop/02_tissue/DUCHINI2026/` from the [Quickstart test image](https://yt-pan.github.io/comet_website/quickstart.html#run-the-pipeline-on-a-test-image) or the [Core03 worked example](https://yt-pan.github.io/comet_website/tutorials/pipeline_steps.html#worked-example-with-core03). The comparison writes to `../crop/03_benchmark/` and leaves the watershed analysis intact. The Core03 crop has no independent cell or nuclear outlines. Here CellSAM crops to the padded tissue region and clears predictions outside the mask. The other methods have no such clipping step. Inspect the images alongside the object counts.

```bash
mamba run -p "$HOME/.cache/comet-tma/envs/images" bash scripts/step03_cell_segmentation/run_step03_segmentation_benchmark.sh \
  --input-dir ../crop/02_tissue/DUCHINI2026 \
  --output-dir ../crop/03_benchmark \
  --methods all --pixel-size 0.28 \
  --nuclear-index 0 \
  --support-index 13 \
  --metrics none \
  --input-has-tissue-mask \
  --checkpoint "$HOME/.deepcell/models/cellsam_v1.2/cellsam_general.pt" \
  --mediar-root "$HOME/.cache/comet-tma/envs/mediar-source" \
  --method-python cellsam="$HOME/.cache/comet-tma/envs/cellsam/bin/python" \
  --method-python cellpose_sam="$HOME/.cache/comet-tma/envs/cellpose/bin/python" \
  --method-python cellpose="$HOME/.cache/comet-tma/envs/cellpose-legacy/bin/python" \
  --method-python stardist="$HOME/.cache/comet-tma/envs/stardist/bin/python" \
  --method-python mediar="$HOME/.cache/comet-tma/envs/mediar/bin/python" \
  --method-python instanseg="$HOME/.cache/comet-tma/envs/instanseg/bin/python"
```

CellSAM detected 1,624 objects, InstanSeg 1,358, Cellpose-SAM 1,296, StarDist 1,251, seeded watershed 1,062, MEDIAR 673 and Cellpose 11. Inspect the unusually sparse Cellpose result before selecting it for another field. Check model files after inference as described in [Installation](https://yt-pan.github.io/comet_website/installation.html#check-the-remaining-models).

![Object counts for the same 960 × 960 field before size filtering](https://yt-pan.github.io/comet_website/_static/figures/core03_step03_method_counts.png)

Object counts for the same 960 × 960 field before size filtering. Counts are sensitive to the target compartment.

### Evaluate paired masks

CellSegmentationEvaluator requires separate cell and nuclear labels on the same pixel grid. This example uses the original fluorescence planes and the two outputs from InstanSeg. Do not include tissue or boundary masks as fluorescence channels.

```bash
mamba run -p "$HOME/.cache/comet-tma/envs/cellsegmentationevaluator" python scripts/step03_cell_segmentation/scripts/cellsegmentationevaluator_worker.py \
  --image ../crop/01_input/DUCHINI2026/DUCHINI2026_core03crop.tiff \
  --cell-mask ../crop/03_benchmark/instanseg/DUCHINI2026_core03crop_instanseg_mask.tiff \
  --nucleus-mask ../crop/03_benchmark/instanseg/DUCHINI2026_core03crop_instanseg_nucleus_mask.tiff \
  --output ../crop/03_benchmark/core03_instanseg_cse.json \
  --pixel-size 0.28
```

The JSON file reports a QualityScore of 1.2519 and a matched cell–nucleus fraction of 0.9070. This reference-free score is not an estimate of accuracy. The remaining six methods have no paired masks in this run. F1 and reference IoU cannot be calculated on Core03.

### Check the Core03 comparison

After evaluating the InstanSeg masks, compare the seven object counts, the CellSAM label image and the two InstanSeg measurements with the published Core03 results.

```bash
mamba run -p "$HOME/.cache/comet-tma/envs/images" python benchmark/verify_tutorial.py .. crop
```

This check uses `../crop/03_benchmark/`. The following phenotype analyses are optional.

### Select a method manually

This example runs a two-method comparison in a separate directory and selects InstanSeg for subsequent measurements. Step 4 reuses the Step 3 masks, including the nuclear labels. Expect 1,358 objects before filtering and 1,356 retained.

```bash
mamba run -p "$HOME/.cache/comet-tma/envs/images" python examples/core03/replay.py --output ../paired --benchmark-methods instanseg,watershed --final-method instanseg --benchmark-metrics none --rscript "$HOME/.cache/comet-tma/envs/celesta/bin/Rscript"
```

To measure how another segmentation affects phenotypes, run the same 15-marker analysis with CellSAM. The second command compares the result with the published CellSAM analysis.

```bash
CELLSAM_PYTHON_BIN="$HOME/.cache/comet-tma/envs/cellsam/bin/python" \
  mamba run -p "$HOME/.cache/comet-tma/envs/images" python examples/core03/replay.py \
  --output ../crop_cellsam --final-method cellsam \
  --rscript "$HOME/.cache/comet-tma/envs/celesta/bin/Rscript"
mamba run -p "$HOME/.cache/comet-tma/envs/images" python examples/core03/compare.py ../crop_cellsam
```

The crop retains 1,575 cells, including 165 unassigned cells (10.48%). Differences from watershed may reflect different cell boundaries, object counts and changes to the CELESTA fit.

![Counts after filtering the CellSAM segmentation.](https://yt-pan.github.io/comet_website/_static/figures/core03_cellsam_phenotypes.png)

Counts after filtering the CellSAM segmentation.

![Positions of the 1,575 retained cells in the Core03 crop.](https://yt-pan.github.io/comet_website/_static/figures/core03_cellsam_spatial.png)

Positions of the 1,575 retained cells in the Core03 crop.

### Analyse the full Core03 image with CellSAM

To analyse the full 4,414 × 4,433 source image, first run the [source download in Step 1](https://yt-pan.github.io/comet_website/tutorials/pipeline_steps.html#step-1-prepare-the-image). The crop is part of this core and is therefore not an independent replicate.

```bash
CELLSAM_PYTHON_BIN="$HOME/.cache/comet-tma/envs/cellsam/bin/python" \
  mamba run -p "$HOME/.cache/comet-tma/envs/images" python examples/core03/replay.py \
  --full --source ../core03.ome.tif --output ../full_cellsam --final-method cellsam \
  --rscript "$HOME/.cache/comet-tma/envs/celesta/bin/Rscript"
mamba run -p "$HOME/.cache/comet-tma/envs/images" python examples/core03/compare.py ../full_cellsam
```

The full core contains 27,290 segmented objects. Of the 27,059 retained cells, 4,417 (16.32%) are unassigned. The largest instance identifier is 79,239, so the merged image uses 32-bit unsigned integers. For the full core, `compare.py` checks image dimensions, object counts, phenotype counts and the result of the label-preservation test. For the CellSAM crop, it also compares individual labels and six tables.

## Use external masks

Use a descriptive identifier such as `imported_pair`. It can represent another algorithm or a manual segmentation. The identifier is independent of all built-in method names.

* For Steps 3 and 4, mirror the image directory structure. Store the cell mask under the image filename and the nuclear mask as `<image_stem>_nucleus_mask.tiff` in a separate directory. Supply both paths to compare paired masks. A cell mask alone is sufficient for whole-cell metrics against a reference.
* Use a single 2D integer TIFF per label image, with 0 for background and a positive integer per instance. Match image dimensions, orientation and pixel grid exactly. Keep reference labels in a separate directory. Use `--metrics ground_truth` with `--ground-truth-dir` for reference scores, or `--metrics both` with an evaluator environment for paired assessment as well.
* For direct entry at Step 5, supply the original image, tissue label image and `<image_stem>_cell_mask.tiff` under their respective roots. Add the nuclear mask directory if available. The Step 4 filenames below also work.

### Example using paired Core03 masks

The example below uses the paired InstanSeg masks from the [Core03 comparison](#core03-without-reference-labels). Run the seven-method comparison on the crop first. The commands import the masks under a new name, reuse them in Step 4 and extract all markers. Core03 has no matched background acquisition, so Step 6 is skipped.

```bash
mkdir -p ../external/cells ../external/nuclei
cp ../crop/03_benchmark/instanseg/DUCHINI2026_core03crop_instanseg_mask.tiff \
  ../external/cells/DUCHINI2026_core03crop.tiff
cp ../crop/03_benchmark/instanseg/DUCHINI2026_core03crop_instanseg_nucleus_mask.tiff \
  ../external/nuclei/DUCHINI2026_core03crop_nucleus_mask.tiff
mamba run -p "$HOME/.cache/comet-tma/envs/images" bash scripts/step03_cell_segmentation/run_step03_segmentation_benchmark.sh \
  --input-dir ../crop/02_tissue/DUCHINI2026 \
  --output-dir ../external/03_benchmark \
  --methods imported_pair --nuclear-index 0 --support-index 13 \
  --precomputed imported_pair=../external/cells \
  --precomputed-nucleus imported_pair=../external/nuclei \
  --input-has-tissue-mask --metrics none
mamba run -p "$HOME/.cache/comet-tma/envs/images" bash scripts/step04_segmentation_benchmark/run_step04_cell_segmentation.sh \
  --input-dir ../crop/02_tissue/DUCHINI2026 \
  --output-dir ../external/04_cells \
  --final-method imported_pair --reuse-from ../external/03_benchmark \
  --nuclear-index 0 --support-index 13 --input-has-tissue-mask --metrics none
mamba run -p "$HOME/.cache/comet-tma/envs/images" python scripts/step05_merge_channels/scripts/merge_channels_mirrored.py \
  --raw_core_dir ../crop/01_input/DUCHINI2026 \
  --tissue_dir ../crop/02_tissue/DUCHINI2026 \
  --cell_mask_dir ../external/04_cells/imported_pair \
  --nucleus_mask_dir ../external/04_cells/imported_pair \
  --output_dir ../external/05_merged/DUCHINI2026 \
  --qc_dir ../external/05_qc \
  --dye_map_json data/input/metadata/dye_map_none.json \
  --n_workers 1
mamba run -p "$HOME/.cache/comet-tma/envs/images" python scripts/step07_single_cell_features/scripts/extract_single_cell_features.py \
  --input_dir ../external/05_merged/DUCHINI2026 \
  --file_pattern DUCHINI2026_core03crop.tiff \
  --output_dir ../external/07_features \
  --aggregations top_50_mean \
  --n_workers 1
```

Expect 1,358 rows in `../external/07_features/singlecell_top_50_mean.csv`. To continue, use that file as the input to [Step 8](https://yt-pan.github.io/comet_website/tutorials/pipeline_steps.html#step-8-filter-cells-by-area-and-marker-completeness) and keep the results separate from the watershed example.

## COMET breast with reference labels

You can start here after [installation](https://yt-pan.github.io/comet_website/installation.html). The three annotated fields come from the [public COMET breast dataset](https://doi.org/10.5281/zenodo.21892721). The package includes the nuclear and CD45 planes under `benchmark/results/fields/` and whole-cell reference labels under `benchmark/results/he/`. For example, `Lunaphore-Breast Cancer_NS-22.tif` corresponds to `Lunaphore-Breast Cancer_NS-22_GTLabelImage.tif`. The first command below creates the two-channel inputs in `../validation/input/`. Use channel 0 for nuclei and channel 1 for CD45. All methods are evaluated over the entire annotated field.

```bash
mamba run -p "$HOME/.cache/comet-tma/envs/images" python benchmark/breast_inputs.py ../validation/input
mamba run -p "$HOME/.cache/comet-tma/envs/images" bash scripts/step02_tissue_segmentation/run_step02_tissue_segmentation.sh \
  --input_dir ../validation/input \
  --output_dir ../validation/tissue \
  --qc_dir ../validation/tissue_qc \
  --dapi_index 0 \
  --use_all_channels_for_tissue \
  --tissue_channel_indices 0,1 \
  --tissue_channel_aggregation rms \
  --n_workers 1

mamba run -p "$HOME/.cache/comet-tma/envs/images" bash scripts/step03_cell_segmentation/run_step03_segmentation_benchmark.sh \
  --input-dir ../validation/tissue \
  --output-dir ../validation/segmentation \
  --methods all --pixel-size 0.28 \
  --ground-truth-dir benchmark/results/he \
  --metrics ground_truth \
  --nuclear-index 0 \
  --support-index 1 \
  --checkpoint "$HOME/.deepcell/models/cellsam_v1.2/cellsam_general.pt" \
  --mediar-root "$HOME/.cache/comet-tma/envs/mediar-source" \
  --method-python cellsam="$HOME/.cache/comet-tma/envs/cellsam/bin/python" \
  --method-python cellpose_sam="$HOME/.cache/comet-tma/envs/cellpose/bin/python" \
  --method-python cellpose="$HOME/.cache/comet-tma/envs/cellpose-legacy/bin/python" \
  --method-python stardist="$HOME/.cache/comet-tma/envs/stardist/bin/python" \
  --method-python mediar="$HOME/.cache/comet-tma/envs/mediar/bin/python" \
  --method-python instanseg="$HOME/.cache/comet-tma/envs/instanseg/bin/python"
```

The reference contains 1,434 cells. Match instances at IoU strictly greater than 0.50. Instance F1 combines precision and recall. Mean matched IoU measures overlap only among matched pairs. Panoptic quality (PQ) combines this overlap with instance F1. Foreground Dice and IoU compare the union of labelled pixels without distinguishing neighbouring cells. The file `metrics.csv` also reports split and merge counts.

![Arithmetic mean of each metric over NS22, NS58 and NS93](https://yt-pan.github.io/comet_website/_static/figures/segmentation_metrics_by_method.png)

Arithmetic mean of each metric over NS22, NS58 and NS93. Each field receives equal weight.

Cellpose-SAM had the highest mean instance F1 (0.607). CellSAM had the highest foreground Dice (0.760). A foreground mask can follow tissue signal closely yet merge neighbouring cells. These fields support a local choice of method. The scores used for selection are not an independent estimate of performance on new tissue.

![Highest and lowest field F1 values for Cellpose-SAM](https://yt-pan.github.io/comet_website/_static/figures/cell_cases.png)

Highest and lowest field F1 values for Cellpose-SAM. Colours distinguish matched objects, missed reference cells and unmatched predictions.

### Evaluate the paired InstanSeg output

Use the two fluorescence planes from the input directory and the existing masks. The comparison specifies 0.28 µm per pixel for the evaluator. Confirm the physical spacing for other acquisitions.

```bash
mamba run -p "$HOME/.cache/comet-tma/envs/images" bash scripts/step03_cell_segmentation/run_step03_segmentation_benchmark.sh \
  --input-dir ../validation/input --output-dir ../validation/paired \
  --methods instanseg --nuclear-index 0 --support-index 1 \
  --precomputed instanseg=../validation/segmentation/instanseg \
  --precomputed-nucleus instanseg=../validation/segmentation/instanseg \
  --metrics cse --pixel-size 0.28 \
  --evaluator-python "$HOME/.cache/comet-tma/envs/cellsegmentationevaluator/bin/python"
```

Expect QualityScores of 3.612, 3.169 and 3.657 for NS22, NS58 and NS93. These measurements depend on image content, channel selection and scale. Do not use them to compare tissue types.

### Combine reference and paired-mask measurements (optional)

To request both types of measurement in one run, use the paired InstanSeg and single-mask watershed outputs as follows. The evaluator omits the appended tissue plane when `--input-has-tissue-mask` is present.

```bash
mamba run -p "$HOME/.cache/comet-tma/envs/images" bash scripts/step03_cell_segmentation/run_step03_segmentation_benchmark.sh \
  --input-dir ../validation/tissue --output-dir ../validation/evaluation \
  --methods instanseg,watershed --nuclear-index 0 --support-index 1 \
  --precomputed instanseg=../validation/segmentation/instanseg \
  --precomputed-nucleus instanseg=../validation/segmentation/instanseg \
  --precomputed watershed=../validation/segmentation/watershed \
  --metrics both --pixel-size 0.28 --input-has-tissue-mask \
  --ground-truth-dir benchmark/results/he \
  --evaluator-python "$HOME/.cache/comet-tma/envs/cellsegmentationevaluator/bin/python"
```

The combined results are in `../validation/evaluation/metrics.csv`. All six predictions have reference metrics. The three InstanSeg pairs also have evaluator scores. The three watershed records show `not_applicable_no_nuclear_mask` for this additional measurement.

### Select by mean F1

Use the seven-method comparison in `../validation/segmentation/` to choose the method for Step 4.

```bash
mamba run -p "$HOME/.cache/comet-tma/envs/images" bash scripts/step04_segmentation_benchmark/run_step04_cell_segmentation.sh \
  --input-dir ../validation/tissue \
  --output-dir ../validation/final_cells \
  --final-method auto --pixel-size 0.28 \
  --reuse-from ../validation/segmentation \
  --metrics none \
  --nuclear-index 0 \
  --support-index 1
```

Step 4 selects Cellpose-SAM and reuses all three masks. Only methods with a valid score on every comparison field are eligible. For a comparison on a subset of images, also provide the model environment and weights for the remaining fields.

### Check the breast segmentation results

Run this check after the seven-method comparison, the [paired InstanSeg evaluation](#evaluate-the-paired-instanseg-output) and Step 4. It compares all 21 predicted masks and their scores with the published breast results, checks the three InstanSeg scores in `../validation/paired/metrics.csv` and verifies that Step 4 reused the three selected masks.

```bash
mamba run -p "$HOME/.cache/comet-tma/envs/images" python benchmark/verify_tutorial.py .. breast
```

### Reproduce the breast figures

The plotting scripts read the published tables and masks in `benchmark/results/`. They also generate panels for other examples, so you only need to run them once.

```bash
mamba run -p "$HOME/.cache/comet-tma/envs/images" python benchmark/primary_figures.py ../figures
mamba run -p "$HOME/.cache/comet-tma/envs/images" python benchmark/validation_examples.py ../figures
```

In `../figures/`, open `segmentation_metrics_by_method.png` for the seven-method comparison and `cell_cases.png` for the fields with the highest and lowest Cellpose-SAM F1.
