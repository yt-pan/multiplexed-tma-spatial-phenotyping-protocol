# Worked examples

After [installation](../../docs/INSTALL.md) run the [included watershed example](../../README.md#run-the-included-tonsil-crop). Use a new output directory for each run. The public [workflow](https://yt-pan.github.io/comet_website/tutorials/pipeline_steps.html) shows each command and expected output. See [cell segmentation](../../docs/SEGMENTATION_BENCHMARK.md) for CellSAM v1.2, paired InstanSeg masks and the seven-method comparison.

## Reconstruct the crop or analyse the full core

```bash
mamba run -p "$HOME/.cache/comet-tma/envs/images" python examples/core03/fetch.py ../core03.ome.tif
mamba run -p "$HOME/.cache/comet-tma/envs/images" python benchmark/check_extraction.py ../core03.ome.tif ../extracted
```

This checks all 14,745,600 intensities and the OME channel names and calibration. To run the entire source image, follow the [full-core CellSAM example](../../docs/SEGMENTATION_BENCHMARK.md#select-a-method-manually). Only the crop has packaged cell-by-cell and pixel comparisons.

## Optional lung B1 from a whole slide

Obtain TMA_downstream_analysis.ome.tiff through the [Lunaphore download center](https://lunaphore.com/download-center-tma-downstream-analysis/) and place it one directory above Protocol. Follow the provider’s conditions. This is a preprocessed 21-channel file of approximately 45 GB. The coordinates in data/input/core_coordinates/TMA_downstream_analysis.csv include absent positions. B1 is the half-open rectangle x = [4325,8435), y = [9935,14045). Offset the exported local centroids before conversion to micrometres. The calibration is 0.23 µm per pixel.

~~~bash
mamba run -p "$HOME/.cache/comet-tma/envs/images" python examples/core03/replay.py --b1 --output ../lung --source ../TMA_downstream_analysis.ome.tiff --final-method watershed --rscript "$HOME/.cache/comet-tma/envs/celesta/bin/Rscript"
~~~

Use b1.json, data/input/metadata/channel_metadata.csv and data/input/celesta/celesta_signature_matrix.csv. Step 2 uses indices 0 through 20. After appending tissue at 21, index 20 (−2) is CD45. Core03 uses nuclear 0 and support 13 with tissue 16. Avoid applying a negative index across panels.


## Input safeguards

Step 4 writes geometry/<method>/<relative mask path>.csv. The replay verifies Step 4 IDs and coordinates against retained rows and writes retained_geometry.csv. Each row flags disconnected components and rounded centroids outside the original label. These are review flags only. No cell is deleted. All columns are defined in [the extended guide](../../benchmark/EXTENDED.md). See [the segmentation installation and benchmark guide](../../docs/SEGMENTATION_INSTALL.md) for selecting methods and evaluation.

Pass only augmented TIFFs to Step 7. The program no longer skips images by name. Every selected TIFF needs a cell_mask channel. Review step07_feature_manifest.csv before using the output. Step 9 requires slide_id and core_id on every row, with a single complete pair. Supply real provenance from the acquisition or measurement table. Do not infer groups from underscores in composite identifiers. Use a new directory after a failed run.

For exports from genuinely separate cores only, run python examples/core03/combine.py combined.csv path1/spatial_phenotypes.csv path2/spatial_phenotypes.csv. The command checks for reused cores and cell identifiers. Keep (slide_id, core_id) as a grouping key in all downstream spatial analyses. This utility does not test physical overlap of distinct acquisitions. Never pool different segmentations of the same region as separate specimens.
