# Core03 validation results

Core03 is the bundled crop used for the complete no-ground-truth demonstration. The current CellSAM result was generated with CellSAM v1.2 and the recorded `cellsam_general.pt` checkpoint. The crop has no independent cell-level annotation, so the benchmark reports the CellSegmentationEvaluator summary together with the cell count and mask provenance.

The compact `fullmarker_cellsam_v12/` record contains the complete CellSAM v1.2 run through tissue segmentation, cell segmentation, feature extraction, full-marker CELESTA assignment and export. `fullmarker_watershed/` contains the checkpoint-free seeded-watershed route.
