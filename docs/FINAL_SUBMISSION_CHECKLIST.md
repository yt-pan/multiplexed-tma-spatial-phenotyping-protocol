# Final submission checklist

Use this checklist before submitting the protocol and the public tutorial.

## Public files

- [x] The installation instructions point to the audited `release/1.0.0-rc.8` branch.
- [x] The tutorial repository contains the current generated HTML pages.
- [x] The protocol archive and its SHA-256 file agree.
- [x] The archive contains no development-only files or old release directories.

## Installation and methods

- [x] Mamba creates the image environment and the selected segmentation environments.
- [x] The method list is identical in the registry, installation guide, tutorial and command-line help.
- [x] The seven available methods are CellSAM, Cellpose-SAM, Cellpose, StarDist, MEDIAR, InstanSeg and seeded watershed.
- [x] External precomputed masks and external commands accept a separate user-defined method ID and record it without treating it as a built-in model.
- [x] The recorded package versions, source revisions, checkpoint names and checkpoint hashes are copied into the run record.
- [x] A small representative input has been run through each selected method with its documented interpreter and checkpoint.

## Channels and masks

- [x] The nuclear and support-channel indices are confirmed from the original image metadata.
- [x] Every cell label is a two-dimensional integer TIFF with background `0`, positive object labels and the source image shape.
- [x] `CellSegmentationEvaluator` is used only when both whole-cell and nuclear labels are available.
- [x] InstanSeg paired output contains both a whole-cell TIFF and a `*_nucleus_mask.tiff`.
- [x] External masks use the documented `--precomputed` and `--precomputed-nucleus` directories.
- [x] Step 5 receives `--nucleus_mask_dir` when the merged OME-TIFF must contain nuclear labels.

## Benchmark and workflow

- [x] Ground-truth runs report precision, recall, instance F1, mean IoU, panoptic quality, Dice and foreground IoU.
- [x] Evaluator-based runs retain failed rows when a nuclear pair is missing.
- [x] The benchmark figure groups the results by metric and separates methods within each metric.
- [x] Step 4 reuses complete Step 3 masks and completes missing inputs.
- [x] Step 7 reads the named `cell_mask` channel from the Step 5 OME-TIFF.
- [x] Step 7 discovers all non-mask intensity channels by default, and the Core03 run carries DAPI plus all 15 protein measurements into Steps 8 and 9.
- [x] The full-marker Core03 run was repeated from the bundled raw image and the selected cell mask with no explicit Step 7 channel subset.
- [x] The public comparison table and figure use the same metric definitions and values.

## Verification recorded for this release

- [x] Sphinx build completed with `-W` and no warnings.
- [x] Segmentation regression tests passed `8/8`.
- [x] Public benchmark offline check passed after adding mean IoU and foreground IoU.
- [x] External paired-mask interface test passed.
- [x] CellSegmentationEvaluator rejects a missing nuclear mask.
- [x] Linux syntax checks passed for the Step 3, Step 4 and Step 5 shell wrappers.
- [x] The WSL regression suite passed all 23 tests.
- [x] The CellSAM v1.2 general checkpoint produced identical Core03 crop labels with the standalone script, the comparison and the final segmentation step.
- [x] The Core03 crop and full core retained 1,575 and 27,059 cells respectively. Both reached Step 11 with all 15 proteins measured. The full-core merge preserved instance IDs above 65,535.
- [x] All 21 primary COMET breast masks were scored against the source labels. The masks, metrics, field means and model records are in `benchmark/results/validation_primary/comet_breast/`.
- [x] All 108 ImmuNet tile inputs and signal arrays were compared with the original archive. The 10 prostate tiles use CD56 and contribute to localisation only.
- [x] The Pan-M provider-mask analysis reproduced all four published tables using its separate three-marker matrix.
- [x] All 392 five-marker ImmuNet fits completed. Macro F1 at 7 pixels was 0.816 and 0.724 for CellSAM v1.2 and 0.819 and 0.746 for Cellpose-SAM (raw, p99).
- [x] All 63 spatial refits completed. Original coordinates reproduced the baseline assignments in the full core and both crop analyses. Twenty permutations per run assessed sensitivity to cell positions.
- [x] Independent refitting of 392 CELESTA models from the distributed ImmuNet measurements reproduced every subtype and pooled call.
- [x] All 236 ImmuNet and Aguado predictions matched their SHA-256 records. All 392 CELESTA fits refer to the corresponding prediction digest.
- [x] The independent point-matching solver and the direct overlap check reproduced the ImmuNet and Aguado scores. All 32 lung XML files matched the original digests.

## Author checks before submission

- [ ] Confirm the manuscript and reviewer replies use the same frozen release, sample sizes, metrics, figure panels and page references.
- [ ] Confirm the interpretation of the marker-defined classes, the absence of independent cell labels on Core03 and the scope of the ImmuNet point labels.
- [ ] Confirm dataset attribution, permission to redistribute the derived material and the terms of use for model weights. Weights are downloaded separately.
- [ ] Confirm the public repository revision and archive checksum in the submission system. Assign the final software version and archival DOI when available.

The supplementary median-intensity fit failed for VEGF. The default top-half mean fit completed. The optional B1 slide is not part of the validated reference set.
