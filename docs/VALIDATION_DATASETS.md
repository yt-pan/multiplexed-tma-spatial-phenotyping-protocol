# Public validation datasets

The release uses public data for each major task. The same public inputs are
used for the protocol checks and for the tutorial examples whenever the input
format permits it.

## Primary examples and validation sets

| Task | Dataset | Public source and contents | Use in the release |
|---|---|---|---|
| End-to-end workflow | Core03 crop | A 960 × 960 crop from the public COMET Core03 OME-TIFF in [Zenodo record 21713660](https://zenodo.org/records/21713660). The crop is defined by `examples/core03/input_bounds.json` and retains the original 16-channel order and 0.28 µm calibration. | Complete tutorial example from tissue selection through spatial export. The current full-marker route measures all 15 protein channels and uses seeded watershed for the selected cell mask. It has no independent cell annotation, so the run does not claim reference accuracy. |
| Cell segmentation | COMET breast fields NS22, NS58 and NS93 | Three public Lunaphore breast fields with matching reference label images in `benchmark/results/he/`. The common input contains nuclear and CD45 planes. StarDist uses only the nuclear plane. | Full comparison of CellSAM, Cellpose-SAM, Cellpose, StarDist, MEDIAR, InstanSeg and seeded watershed. The reference labels support instance F1, precision, recall, mean IoU, foreground IoU, Dice, PQ, split and merge counts. |
| Cell-type assignment | ImmuNet validation split | 108 public validation tiles from the ImmuNet data release. Ninety-eight CD20 tiles contain 5,620 annotated points (1,400 T cells, 877 B cells and 3,343 other points). Ten CD56 prostate tiles support localization checks and are excluded from the two-class score. The analysis retains DAPI and all five panel markers, CD3, FOXP3, CD20, CD45RO and CD8. | Full comparison of the published CellSAM and Cellpose-SAM segmentation paths followed by full-panel marker measurement and phenotype assignment. Results are scored against the provider point labels. |
| Tissue segmentation | TwI/MSKCC PD-L1 lung collection | 32 public lung images with provider polygon annotations obtained from the pinned Zenodo records used by `benchmark/transfer/lung_data.py`. | Full tissue-mask comparison using polygon rasterization, Dice and annotation-geometry audit. |

## Lung illustrations

All 32 slides contribute to the summary. Three have out-of-bounds polygon vertices. Slides 3756001 and 3756290 share identical polygon rings and 3756001 also has out-of-bounds vertices. The illustration excludes the union of these flags and shows 3756012 (Dice 0.997) and 3756275 (Dice 0.418), the highest and lowest final Dice among the other 28 slides. This is a geometry screen, not an independent review of annotation quality.

## Mask and metric rules

Reference cell annotations are two-dimensional integer label images. The
background is zero and each object has a positive integer label. Whole-cell
and nuclear masks are kept as separate files. `CellSegmentationEvaluator` is
run only when both masks are available. InstanSeg supplies both masks for the
primary COMET run. Reference-cell metrics remain available when only one label image is provided. The StarDist fluorescence model targets nuclei and the watershed foreground is restricted to DAPI-positive regions. Both are proxies when compared with whole-cell outlines.

The COMET comparison groups scores by metric and reports every available
method. CD45 is a common input channel for the comparison. It is not part of a
method name and does not indicate a CellSAM-specific input.

## Additional public checks

The package retains compact results for Aguado tonsil crops, MIBI melanoma,
Pan-M, CRC CODEX, Xenium/RNA checks, HHGM and the resolution sensitivity
analysis. These checks support transferability and data-integrity claims. They
are supplementary analyses and are not used as the primary examples above.

## Reproducibility records

Full inference outputs are kept in an external run directory during analysis
to avoid duplicating large public archives inside the repository. The release
retains compact manifests, metrics, hashes, method-selection records and
figures under `benchmark/results/validation_primary/`. Raw downloads can be
recreated with the commands in `benchmark/transfer/README.md`.

The seven-method COMET breast comparison uses unweighted field means. The highest mean instance F1 was 0.607 for Cellpose-SAM. The separate pooled marker comparison uses a different preprocessing procedure.

All 392 ImmuNet CELESTA fits completed, using CD3, FOXP3, CD20, CD45RO and CD8.
DAPI was measured separately. The five-row matrix in
`benchmark/transfer/immunet_signature.csv` specifies four T-cell patterns and
one B-cell pattern. Pool T-cell subtypes only for scoring. At a 7-pixel
one-to-one matching radius, macro F1 was 0.816 (raw) and 0.724 (p99) for
CellSAM v1.2, and 0.819 and 0.746 respectively for Cellpose-SAM. The
fractions of the 3,343 negative points called T or B were 0.024 and 0.319
for CellSAM and 0.020 and 0.254 for Cellpose-SAM. The correct-call fraction
includes all 2,277 annotated T and B cells, even when unmatched or unassigned.
These are sampled-point comparisons. They do not measure boundary accuracy or
establish the identities of T-cell subtypes.

The completed TwI run gave a final tissue-mask Dice median of 0.836 across all
32 images, with a mean of 0.806 and a range of 0.148–0.997. These values and the per-image tables
are retained under `benchmark/results/validation_primary/immunet/` and
`benchmark/results/validation_primary/twi_lung/`.

The Core03 cell-segmentation comparison is a no-ground-truth demonstration.
All seven methods were run on the complete crop. InstanSeg generated paired
whole-cell and nuclear masks, and CellSegmentationEvaluator gave a QualityScore
of 1.2519 with 0.9070 of cells matched to nuclei. These reference-free values
are kept separate from the ground-truth metrics reported for the COMET breast
fields.

The full-marker Core03 workflow is retained separately under
`benchmark/results/validation_primary/core03_crop/fullmarker_watershed/`. It
contains 1,062 segmented objects, 793 retained cells and 15 protein columns in
the CELESTA input. The eight output classes are marker-defined broad classes.
Several channels are broadly positive or sparse in this crop, so these labels
do not provide independently annotated cell-type validation.

The CellSAM v1.2 full-marker route is retained under
`benchmark/results/validation_primary/core03_crop/fullmarker_cellsam_v12/`. It
contains 1,624 CellSAM instances, 1,575 retained cells, 15 protein columns,
1,575 CELESTA assignments and 1,575 spatial-export rows. It uses the recorded
`cellsam_general.pt` checkpoint and has the same no-independent-ground-truth
limitation.

The complete Core03 source image (4,414 × 4,433 pixels) also ran through
Step 11 with the same CellSAM v1.2 checkpoint and 15-marker signature. It
contained 27,290 segmented objects and 27,059 retained cells, of which 4,417
were unassigned. The crop is part of this image. Results from the two regions
are not independent replicates. See [Core03 commands](../examples/core03/README.md).

## Additional CellSAM comparisons

The general v1.2 checkpoint was also evaluated on all three MIBI melanoma
fields and ten Aguado tonsil crops. With strict instance IoU greater than
0.50, pooled F1 was 0.492 for melanoma and 0.592 for tonsil. The corresponding
counts and scores are in `benchmark/results/mmscores.csv` and
`benchmark/results/transfer/aguado/instances.csv`. These pooled values use
combined counts. The main COMET breast table averages field scores.

The two ImmuNet object archives retain both subtype and binary assignments.
Repeating all 392 fits from the distributed measurements reproduced both sets
of assignments. A separate matching solver confirmed the point-level scores.
The prediction digests in `benchmark/results/transfer/audit/prediction_sha256.csv`
cover both networks on 108 ImmuNet tiles and 10 Aguado fields.
