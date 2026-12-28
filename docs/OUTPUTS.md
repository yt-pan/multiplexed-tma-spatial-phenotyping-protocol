# Output files

Choose an output directory for each step. The numbered folders below follow the [workflow for your own images](https://yt-pan.github.io/comet_website/tutorials/own_data.html). They are relative to your analysis directory. Replace `<slide>`, `<method>` and `<measurement>` with the slide identifier, segmentation method and intensity measurement you used. The number of rows depends on the images, segmentation and filtering criteria.

## Images and masks

| Step | Example location | What to inspect |
|---|---|---|
| 1. Extract cores | `01_input/<slide>/` | One multichannel OME-TIFF per extracted core. Check the orientation and core identifiers. If you start with individual cores, use those images directly. |
| 2. Segment tissue | `02_tissue/<slide>/`, `02_qc/` | The final channel is the binary tissue mask. Compare the outlines with the fluorescence image and review `tissue_segmentation_summary.csv`. |
| 3. Compare methods (optional) | `03_benchmark/` | Each method has its own label images. Use `segmentation_manifest.csv` to locate predictions and `metrics.csv` to inspect the requested scores. |
| 4. Segment cells | `04_cells/<method>/` | One whole-cell or proxy label image per field, plus nuclear labels when available. Check for merged or fragmented cells. |
| 5. Merge channels | `05_merged/<slide>/`, `05_qc/` | The merged OME-TIFF contains intensity planes, masks and boundaries. Identify the planes by name because their positions depend on the panel and available masks. |
| 6. Inspect background subtraction (optional) | `06_qc/` | For markers with matched background channels, review `qc_panels/` and `background_qc_manifest.csv`. Step 5 performs the subtraction. |

Steps 3 and 4 preserve the input subdirectories beneath each method folder. For an input named `<image_stem>.tiff`, look for `<image_stem>_<method>_mask.tiff` in Step 3 and `<image_stem>_<method>_cell_mask.tiff` in Step 4. Paired nuclear masks end in `_nucleus_mask.tiff`. See [Use external masks](https://yt-pan.github.io/comet_website/tutorials/segmentation.html#use-external-masks) for imported labels.

## Measurements and phenotypes

| Step | Example location | What to inspect |
|---|---|---|
| 7. Measure cells | `07_features/singlecell_<measurement>.csv` | Each requested intensity summary has a separate table with one row per measured instance. Use `unique_cell_id` to compare measurements. |
| 8. Filter cells | `08_qc/filtered_singlecell.csv` | Check the retained and excluded counts in `step08_summary.json`. The separate `normalized_marker_matrix.csv` contains the selected markers after any requested transformations. |
| 9. Prepare CELESTA input | `09_prepared/` | `celesta_input.csv` contains cell identifiers, Y and X coordinates and measurements in the marker order of `celesta_signature_matrix.csv`. Prepare each core separately. |
| 10. Assign phenotypes | `10_celesta/celesta_cell_assignments.csv` | Inspect `Final cell type` and the fraction of cells labelled `Unknown`. The possible phenotypes depend on the signature matrix. |
| 11. Export spatial data | `11_export/` | `scope_input.csv` contains the spatial data. `scope_input_with_metadata.csv` retains the feature columns alongside the assignments. |

If you use [per-core phenotyping](https://yt-pan.github.io/comet_website/tutorials/own_data.html#steps-911-fit-celesta-and-export-each-core), `cores.csv` records the slide, core, directory and retained cell count for each completed fit. Each core directory includes its own filtered table and Steps 9–11. For the export check, specify that core directory.

## Spatial coordinates and cell identifiers

Step 11 writes one row per retained cell, including cells labelled `Unknown`. The assignment and feature tables must contain the same nonempty, unique cell identifiers. Match cells by identifier because the export can reorder rows.

| Column in `scope_input.csv` | Meaning |
|---|---|
| `ImageID` | Image identifier. Use a combination of slide and core identifiers when core names recur across slides. |
| `CellID` | Identifier shared by the feature and assignment tables. The workflow uses `unique_cell_id` from Step 7. |
| `Celltype` | Assigned phenotype or `Unknown`. |
| `X`, `Y` | Coordinates supplied to Step 11. With the Step 7 centroids, these are image pixels measured from the upper left, with X increasing to the right and Y downwards. |

For an unrotated crop, add its starting column to X and its starting row to Y to obtain source-image coordinates. Multiply each coordinate by the pixel spacing along that axis to express it in micrometres. Step 11 copies the coordinate columns you select. To measure distances across fields, first map the fields to a common spatial reference.

Use the [Quickstart export check](https://yt-pan.github.io/comet_website/quickstart.html#check-the-spatial-export) to compare cell identifiers, phenotypes and coordinates across the three tables.
