# Input data

For commands that use your own data, see [Analyse your own images](https://yt-pan.github.io/comet_website/tutorials/own_data.html).

## Starting with images

- **Whole TMA slide (Step 1).** Provide a multichannel OME-TIFF and a CSV file with one row per core. Use the columns `Core ID`, `y` and `x`. Give each range in full-resolution pixels as `start:stop`, excluding the stop position.
- **Individual cores (Step 2).** Provide one multichannel OME-TIFF per core. Skip Step 1 and omit the coordinate CSV.

Use distinct filename stems in each directory. Keep only the intended image TIFFs in each input directory. Separate panels with different channel orders. Use aligned channels in `CYX` order (channel, height, width) with distinct channel names. Identify the nuclear stain and, for methods that use a second channel, a marker that outlines the cells of interest. Channel indices start at 0.

Step 2 creates the tissue mask and Step 4 produces the cell labels. You can skip the comparison in Step 3. For cell typing, provide a CELESTA signature matrix in Step 9 with marker names that match the measurements.

## Define core coordinates

Use the orientation and pixel grid of the source image. Record the upper and lower row limits in `y` and the left and right column limits in `x`. The start is zero-based and the stop is excluded. Name the CSV after the slide. For example, the following rows in `slide_A.csv` describe one core and one empty position.

```text
Core ID,y,x
A01,100:600,200:700
A02,,
```

Step 1 writes `slide_A/slide_A_A01.tiff` for this example. Keep both ranges empty for a missing core. Step 1 rejects a single missing range, reversed or out-of-bounds coordinates, duplicate identifiers and overlaps. Use `--allow-overlap` only when overlapping regions are intentional. Review a slide overview with core identifiers before extraction. A rectangular crop preserves the image orientation. Apply any required rotation to all channels and masks together and record the transform.

The command below assumes that the slide and coordinate table are in `../data/`. Replace the example filenames and coordinates with your own. Skip this command if the cores are already separate images.

```bash
mamba run -p "$HOME/.cache/comet-tma/envs/images" python scripts/step01_dearray/scripts/dearray_pyometiff_v2.py \
  --slide_image_path ../data/slide_A.ome.tif \
  --dearray_coor_csv_path ../data/slide_A.csv \
  --output_dir ../analysis/01_input
```

## Match the marker panel to the tissue

Use the image metadata to identify the channels for tissue selection and cell segmentation. A marker restricted to one lineage can leave other cell boundaries faint. Inspect representative regions before choosing a channel. If you plan to subtract background, supply registered background channels and a marker-to-dye mapping in Step 5.

Reserve `cell_mask`, `tissue_mask`, `nucleus_mask` and their boundary and outline names for label images. Avoid naming intensity channels after identifier columns or using the `_BCV` suffix reserved for variation measurements.

For CELESTA, begin the signature CSV with `Cell_type` and `Lineage_level`. Give each phenotype a unique name and lineage code. Use the exact marker column names from Step 7, including any dye suffixes. Enter `1` for expected expression, `0` for low or absent expression and `NA` for an unspecified marker. Each marker in the signature needs a finite measurement in every cell used for the fit.

## Starting at a later step

The paths below match the [output reference](https://yt-pan.github.io/comet_website/reference/outputs.html). Follow the [commands for your own images](https://yt-pan.github.io/comet_website/tutorials/own_data.html).

| Starting step | What to provide |
|---|---|
| 3. Compare cell segmentation methods (optional) | A multichannel image with the nuclear and surface-marker channels identified. If you use the Step 2 image in `02_tissue/`, its last channel contains the tissue mask. |
| 4. Segment cells | The image from `02_tissue/` and the nuclear and surface-marker channel indices. To reuse predictions, select a method and provide `03_benchmark/` as well. |
| 5. Merge images and masks | The original core image from `01_input/`, its tissue mask from `02_tissue/` or a separate 0/1 mask named `<image_stem>_tissue_mask.tiff`, and the selected whole-cell labels from `04_cells/` or an [external segmentation](https://yt-pan.github.io/comet_website/tutorials/segmentation.html). |
| 6. Check background correction (optional) | The merged image from `05_merged/` and the mapping between marker and background channels. |
| 7. Measure individual cells | A merged OME-TIFF from `05_merged/` with the intensity channels and a `cell_mask` channel. Step 7 reads the slide ID from the parent directory and the core ID from the filename. |
| 8. Filter cells | A table with one row per cell and one column per marker, such as `07_features/singlecell_top_50_mean.csv`. Include `cell_area` for area filtering. |
| 9. Prepare CELESTA input | `08_qc/filtered_singlecell.csv` for one slide and core, plus the signature matrix. The table must include slide, core and cell IDs, centroid coordinates and every marker in the signature. |
| 10. Assign cell types | `celesta_input.csv` and `celesta_signature_matrix.csv` from `09_prepared/`. |
| 11. Export spatial data | `10_celesta/celesta_cell_assignments.csv` and the retained feature rows with matching cell IDs, an image ID and centroid coordinates. The Step 11 example adds the image ID and saves these rows as `08_qc/for_export.csv`. |

### Additional inputs for cell segmentation

- **InstanSeg and CellSegmentationEvaluator** use the image pixel size in µm per pixel. Set `--pixel-size` to the value for your acquisition.
- **Reference-based metrics** such as instance F1 require annotated cell labels.
- **CellSegmentationEvaluator** requires paired whole-cell and nuclear labels. You can use the two masks generated by InstanSeg.
