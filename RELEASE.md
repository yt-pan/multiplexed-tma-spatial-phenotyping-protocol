# COMET TMA 1.0.0-rc.10

The release tag is `1.0.0-rc.10`. Use the matching [tutorial](https://yt-pan.github.io/comet_website/) and [installation guide](docs/INSTALL.md). The ZIP under `release-assets/` contains the tracked source and data with `SHA256SUMS.txt`. Check the ZIP from its directory using `sha256sum -c COMET-TMA-1.0.0-rc.10.sha256`. Check the unpacked files from the protocol root using `sha256sum -c SHA256SUMS.txt`.

## Changes

- Added a [workflow for your own images](docs/OWN_DATA.md) and per-core CELESTA fits with identifier, phenotype and coordinate checks.
- Tissue selection uses the requested channel indices or the full panel by default. Step 5 accepts custom overlay channels and skips subtraction unless a mapping is supplied. Step 7 checks that all measured images have the same panel. InstanSeg and CellSegmentationEvaluator require explicit acquisition spacing.
- Retained all 32 lung slides for quantitative summaries. The two illustrative overlays use the highest and lowest Dice among the 28 slides without out-of-bounds vertices or shared polygon rings.
- Updated the Linux tutorial commands, tests and output documentation. The seven-method reference predictions and external validation results are retained from the preceding candidate.

For scope, execution settings and limitations see [REPRODUCIBILITY.md](docs/REPRODUCIBILITY.md). This is a release candidate. No manuscript, reviewer correspondence, proprietary slide or model weights are part of the release.
