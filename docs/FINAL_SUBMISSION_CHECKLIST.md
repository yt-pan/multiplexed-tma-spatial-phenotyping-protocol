# Release checklist · 1.0.0-rc.10

## Protocol and tutorial

- Verify the tag, ZIP digest and all entries in `SHA256SUMS.txt`. Use [Installation](INSTALL.md) and the seven-method [model definitions](segmentation_methods.json).
- Check 27 general and 11 segmentation tests, the five offline commands and the paired and unpaired examples.
- Run the [own-image checks](REPRODUCIBILITY.md#custom-image-checks) with and without matched background channels. Confirm the chosen markers and the per-core exports.
- Match both Core03 watershed routes, all 15 CELESTA markers, 793 retained cells and the 11-column spatial table. Report the nested whole-core analysis separately.
- Check all 21 COMET breast predictions, the three automatically reused masks and the paired evaluator results. Report mean field F1 and matched IoU separately from pooled comparisons.
- Verify the 32 TwI slides, 108 ImmuNet tiles, 216 ImmuNet mask digests and 392 fits. Retain negative and unmatched point counts. Distinguish the 32-slide analysis from the 28 slides eligible for the lung illustrations.
- Inspect the [reproduction record](REPRODUCIBILITY.md), the [public data descriptions](VALIDATION_DATASETS.md) and the tutorial figures.

## Author checks before submission

- [ ] Confirm the manuscript and reviewer replies use the same frozen release, sample sizes, metrics, figure panels and page references.
- [ ] Confirm the interpretation of the marker-defined classes, the absence of independent cell labels on Core03 and the scope of the ImmuNet point labels.
- [ ] Confirm dataset attribution, permission to redistribute the derived material and the terms of use for model weights. Weights are downloaded separately.
- [ ] Confirm the public repository revision and archive checksum in the submission system. Assign the final software version and archival DOI when available.

The supplementary median-intensity fit failed for VEGF. The default top-half mean fit completed. The optional B1 slide is not part of the validated reference set.
