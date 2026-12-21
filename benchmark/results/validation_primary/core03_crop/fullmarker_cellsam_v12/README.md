# Core03 CellSAM v1.2 full-marker result

This directory records a complete Core03 crop run from the bundled calibrated
input through tissue selection, CellSAM v1.2 cell segmentation, channel merge,
feature extraction, CELESTA and spatial export.

The run used the official pinned CellSAM source commit
`362a8e521bcd7313d5cb280bcd4cfc12977c1e9f` and the local
`cellsam_general.pt` checkpoint with SHA-256
`e3e3b5ab41cd35fa80d7442fa83f0c092ddffabe2468c016590b9dfc1b5ddd3e`.
CellSAM generated 1,624 instances. After the recorded area
filter, 1,575 cells entered CELESTA. Step 9 included all 15 protein markers,
Step 10 assigned a marker-defined class to 1,410 cells and left 165 unassigned. Step 11 exported all 1,575 rows.

Core03 has no independent cell-level ground truth. The phenotype labels are
marker-defined classes and should not be interpreted as independently verified
cell types. The seeded-watershed result remains the default tutorial route
because it does not require an external checkpoint. This directory is the
optional CellSAM v1.2 route.
