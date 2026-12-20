# Final submission checklist

Use this checklist before submitting the protocol and the public tutorial.

## Public files

- [ ] The protocol repository points to the intended rc8 commit and tag.
- [ ] The tutorial repository contains the current generated HTML pages.
- [ ] The protocol archive and its SHA-256 file agree.
- [ ] The archive contains no development-only files or old release directories.

## Installation and methods

- [ ] Mamba creates the image environment and the selected segmentation environments.
- [ ] The method list is identical in the registry, installation guide, tutorial and command-line help.
- [ ] The seven available methods are CellSAM, Cellpose-SAM, Cellpose, StarDist, MEDIAR, InstanSeg and seeded watershed.
- [ ] The recorded package versions, source revisions, checkpoint names and checkpoint hashes are copied into the run record.
- [ ] A small representative input has been run through each selected method with its documented interpreter and checkpoint.

## Channels and masks

- [ ] The nuclear and support-channel indices are confirmed from the original image metadata.
- [ ] Every cell label is a two-dimensional integer TIFF with background `0`, positive object labels and the source image shape.
- [ ] `CellSegmentationEvaluator` is used only when both whole-cell and nuclear labels are available.
- [ ] InstanSeg paired output contains both `*_cell_mask.tiff` and `*_nucleus_mask.tiff`.
- [ ] External masks use the documented `--precomputed` and `--precomputed-nucleus` directories.
- [ ] Step 5 receives `--nucleus_mask_dir` when the merged OME-TIFF must contain nuclear labels.

## Benchmark and workflow

- [ ] Ground-truth runs report precision, recall, instance F1, mean IoU, panoptic quality, Dice and foreground IoU.
- [ ] Evaluator-based runs retain failed rows when a nuclear pair is missing.
- [ ] The benchmark figure groups the results by metric and separates methods within each metric.
- [ ] Step 4 reuses complete Step 3 masks and completes missing inputs.
- [ ] Step 7 reads the named `cell_mask` channel from the Step 5 OME-TIFF.
- [ ] The public comparison table and figure use the same metric definitions and values.

## Verification recorded for this release

- [x] Sphinx build completed with `-W` and no warnings.
- [x] Segmentation regression tests passed `6/6`.
- [x] Public benchmark offline check passed after adding mean IoU and foreground IoU.
- [x] External paired-mask interface test passed.
- [x] CellSegmentationEvaluator rejects a missing nuclear mask.
- [x] Linux syntax checks passed for the Step 3, Step 4 and Step 5 shell wrappers.

Full inference with external model weights remains an item to record for the
specific hardware, checkpoint files and image panel used for the final
submission run.
