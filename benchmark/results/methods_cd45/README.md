# Public CD45 cell-segmentation comparison

These label images are the actual outputs used for the release comparison in
`benchmark/results/scores.csv`. All seven methods were run on the same three
public COMET breast fields, `NS22`, `NS58` and `NS93`. The input stack is
`CYX` with channel 0 as the nuclear signal and channel 1 as CD45. CD45 is the
common surface-marker channel used for every method in this table.

The reference labels are in `../he/` and the input arrays are in `../fields/`.
Each method directory contains one whole-cell label TIFF per field.
`InstanSeg/nuclei/` contains its paired nuclear label TIFFs. Background is 0
and each cell has one positive integer label.

The recorded run manifests and provenance files are in `run_records/`. They
include the method environment, checkpoint or model name, channel selection,
input hash, output hash and mask-pair status. The supplementary CellSAM
marker-variant table is in `../supplementary/segmentation_marker_variants_scores.csv`.
