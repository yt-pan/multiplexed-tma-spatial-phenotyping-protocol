# Worked examples

Start at the Protocol root after [installation](../../docs/INSTALL.md). Keep the environment variables documented there, including the selected image interpreter, CELLSAM_PYTHON_BIN and R_LIBS_USER. The small input and the offline benchmark are bundled. Weights remain external. Use working directories without existing outputs.

## A. Crop supplied with this release

~~~bash
python examples/core03/replay.py --output ../crop --final-method watershed --rscript "$HOME/.cache/comet-tma/envs/celesta/bin/Rscript"
~~~

The 16-channel image in crop.ome.tif is a full-resolution crop of [Core03](https://zenodo.org/records/21713660), with the original plane order and 0.28 µm calibration. The default tutorial route builds the tissue image from all 16 channels, uses the included seeded-watershed method for Step 4 and measures all 15 protein channels in Steps 7–10. See download.json, input_bounds.json, source_channels.csv, panel.json and signature.csv here. Two-dimensional arrays use row then column. Pixel centroids in the export are x right, y down from (0,0). Add (650,1510) to recover source-core x and y. Multiplication by 0.28 then gives µm. No slide offset is known.

## B. Reconstruct the input or use the entire core

~~~bash
python examples/core03/fetch.py ../core03.ome.tif
python examples/core03/replay.py --source ../core03.ome.tif --output ../reconstructed --final-method watershed --rscript "$HOME/.cache/comet-tma/envs/celesta/bin/Rscript"
python examples/core03/replay.py --source ../core03.ome.tif --full --output ../full --final-method watershed --rscript "$HOME/.cache/comet-tma/envs/celesta/bin/Rscript"
~~~

If HTTP byte ranges are unavailable, obtain COMET_ome_tiff.zip from the source record and extract COMET_ome_tiff/core03_comet.ome.tif as ../core03.ome.tif. The SHA-256 of the original member must match download.json. Regenerated OME files may have different UUIDs. Compare pixel labels and numbers in tables.

## C. Lung B1 from a whole slide

Obtain TMA_downstream_analysis.ome.tiff through the [Lunaphore download center](https://lunaphore.com/download-center-tma-downstream-analysis/) and place it one directory above Protocol. Follow the provider’s conditions. This is a preprocessed 21-channel file of approximately 45 GB. The coordinates in data/input/core_coordinates/TMA_downstream_analysis.csv include absent positions. B1 is the half-open rectangle x = [4325,8435), y = [9935,14045). Offset the exported local centroids before conversion to micrometres. The calibration is 0.23 µm per pixel.

~~~bash
python examples/core03/replay.py --b1 --output ../lung --source ../TMA_downstream_analysis.ome.tiff --final-method watershed --rscript "$HOME/.cache/comet-tma/envs/celesta/bin/Rscript"
~~~

Use b1.json, data/input/metadata/channel_metadata.csv and data/input/celesta/celesta_signature_matrix.csv. Step 2 uses indices 0 through 20. After appending tissue at 21, index 20 (−2) is CD45. Core03 uses nuclear 0 and support 13 with tissue 16. Avoid applying a negative index across panels.

## What to inspect

| Step | Folder | Check |
|---|---|---|
| 1 | 01_input | Calibrated input. Only B1 requires whole-slide extraction. |
| 2 | 02_tissue, 02_qc | Initial, excluded and retained regions in the NPZ. Use tissue_fraction_of_image for image coverage. |
| 3 | 03_benchmark | Optional multi-method benchmark. The manifest records selected inputs, methods, versions, checkpoint hashes and metric status. |
| 4 | 04_cells, 04_qc | Final selected mask under the method folder, followed by mask summary, overlays and per-label geometry. A complete Step 3 result is reused and a partial result is completed. |
| 5 | 05_merged, 05_qc | Original channels followed by tissue mask, tissue outline, instance mask and instance outline. Check label dtype and metadata. |
| 6 | Optional | No calibrated pairs for either source. See the paired control in tests/regression.py. |
| 7 | 07_features | singlecell_top_50_mean.csv before filtering. |
| 8 | 08_qc | filtered_singlecell.csv and step08_summary.json. The normalized matrix is excluded from assignment. |
| 9 | 09_prepared | celesta_input.csv, matched signature and marker report. One core per fit. |
| 10 | 10_celesta | celesta_cell_assignments.csv and gmm_seeds.csv. |
| 11 | 11_export | scope_input.csv plus the top-level spatial_phenotypes.csv and summary.json. |

The runner checks original intensities, label pixels, dimensions, channel names, calibration, ID sets, areas, finite markers, coordinates and assignments. Step 7 discovers all non-mask intensity channels by default, so the bundled route measures DAPI and all 15 protein channels before Step 8 filters cells and Step 9 prepares the 15-marker CELESTA input. Explicit Step 7 channel arguments can be used for a deliberate subset. Run `python examples/core03/compare.py ../crop_cellsam` only for a Core03 run using CellSAM v1.2 with the general checkpoint. It compares summary values except timings. For the crop it checks exact masks and six tables with numeric tolerances rtol 10⁻⁹ and atol 10⁻⁸. For full Core03 it checks aggregate values. B1 has no distributed reference. Keep logs for any discrepancies.

## Input safeguards

Step 4 writes geometry/<method>/<relative mask path>.csv. The replay verifies Step 4 IDs and coordinates against retained rows and writes retained_geometry.csv. Each row flags disconnected components and rounded centroids outside the original label. These are review flags only. No cell is deleted. All columns are defined in [the extended guide](../../benchmark/EXTENDED.md). See [the segmentation installation and benchmark guide](../../docs/SEGMENTATION_INSTALL.md) for selecting methods and evaluation.

Pass only augmented TIFFs to Step 7. The program no longer skips images by name. Every selected TIFF needs a cell_mask channel. Review step07_feature_manifest.csv before using the output. Step 9 requires slide_id and core_id on every row, with a single complete pair. Supply real provenance from the acquisition or measurement table. Do not infer groups from underscores in composite identifiers. Use a new directory after a failed run.

For exports from genuinely separate cores only, run python examples/core03/combine.py combined.csv path1/spatial_phenotypes.csv path2/spatial_phenotypes.csv. The command checks for reused cores and cell identifiers. Keep (slide_id, core_id) as a grouping key in all downstream spatial analyses. This utility does not test physical overlap of distinct acquisitions. Never pool different segmentations of the same region as separate specimens.

## Full-marker Core03 result

The current full-marker run starts from the bundled crop and executes the
actual Step 2, Step 4, Step 5 and Steps 7–11 file chain. It uses seeded
watershed for the selected cell mask so that the default example does not
require an external CellSAM checkpoint. CellSAM v1.2 can be selected with
`--final-method cellsam --model /path/to/cellsam_general.pt`. The compact result directory
is `benchmark/results/validation_primary/core03_crop/fullmarker_watershed/`.
It contains the all-marker feature table, filtered table, CELESTA input,
assignment table, spatial export, hashes and provenance.

The run produced 1,062 segmented objects, retained 793 cells after the area
filter and passed 793 matching cell IDs into Step 11. The signature contains
all 15 protein measurements. The resulting labels are broad marker-defined
classes, and Core03 has no independent cell-level ground truth.

## CellSAM v1.2 reference runs

Use the general checkpoint described in [the installation guide](../../docs/INSTALL.md).
Run the commands below after downloading Core03 with `fetch.py`. Keep the
full core and the crop separate because they cover overlapping tissue.

~~~bash
export CELLSAM_PYTHON_BIN="$HOME/.cache/comet-tma/envs/cellsam/bin/python"
export R_SCRIPT_BIN="$HOME/.cache/comet-tma/envs/celesta/bin/Rscript"
python examples/core03/replay.py --output ../crop_cellsam --final-method cellsam
python examples/core03/compare.py ../crop_cellsam
python examples/core03/replay.py --source ../core03.ome.tif --full --output ../full_cellsam --final-method cellsam
python examples/core03/compare.py ../full_cellsam
~~~

| Region | Instances | Retained | Assigned | Unassigned |
|---|---:|---:|---:|---:|
| Crop | 1,624 | 1,575 | 1,410 | 165 |
| Full core | 27,290 | 27,059 | 22,642 | 4,417 |

Both runs use the same 15-marker signature. Each export includes every retained
cell, including unassigned cells. The full core requires a 32-bit label image
because the largest instance ID is 79,239. The pipeline verifies the original
channels and labels after merging. Blank tiles are treated as background.
Inference exceptions stop processing.
