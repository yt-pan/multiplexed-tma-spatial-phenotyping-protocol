# Final submission checklist

Use this checklist before submitting the protocol and the public tutorial.

## Public files

- [ ] The protocol repository points to the intended rc8 commit and tag.
- [ ] The tutorial repository contains the current generated HTML pages.
- [ ] The protocol archive and its SHA-256 file agree.
- [ ] The archive contains no development-only files or old release directories.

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
- [x] Segmentation regression tests passed `6/6`.
- [x] Public benchmark offline check passed after adding mean IoU and foreground IoU.
- [x] External paired-mask interface test passed.
- [x] CellSegmentationEvaluator rejects a missing nuclear mask.
- [x] Linux syntax checks passed for the Step 3, Step 4 and Step 5 shell wrappers.
- [x] The WSL regression suite passed all 22 tests.

The public CD45 comparison now records full inference for all seven methods
on NS22, NS58 and NS93. The exact model identities and output hashes are in
`benchmark/results/methods_cd45/run_records/`.
