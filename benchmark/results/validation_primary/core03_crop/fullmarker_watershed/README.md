# Core03 full-marker result

This directory contains compact outputs from an end-to-end run that started
with `examples/core03/crop.ome.tif` and executed Step 2, Step 4, Step 5 and
Steps 7–11. The selected Step 4 method was the included seeded watershed
baseline. The run measured DAPI and all 15 protein channels, and passed the 15
protein measurements to CELESTA.

The run produced 1,062 segmented objects and retained 793 cells after the
configured area filter. The CELESTA assignment table and the SCOPE-compatible
export each contain 793 cell IDs. `celesta_fullmarker_provenance.json` records
the source hash, mask hash, signature, counts and ID checks.

Core03 has no independent cell-level ground truth. The eight output classes are
broad marker-defined classes. Several channels are broadly positive or sparse
in this crop, so these assignments are a workflow demonstration and do not
provide independently annotated cell-type validation.

The historical CellSAM v1.1 checkpoint was not used in this run because its
old public download endpoint is unavailable. CellSAM remains an optional Step
4 method when the recorded checkpoint is available.
