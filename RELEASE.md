# COMET TMA 1.0.0-rc.9

The release tag is `1.0.0-rc.9`. Use the matching [tutorial](https://yt-pan.github.io/comet_website/) and [installation guide](docs/INSTALL.md). The ZIP under `release-assets/` contains the tracked source and data with `SHA256SUMS.txt`. Check the ZIP from its directory using `sha256sum -c COMET-TMA-1.0.0-rc.9.sha256`. Check the unpacked files from the protocol root using `sha256sum -c SHA256SUMS.txt`.

## Changes

- Linux environments now specify the image libraries, R dependencies, model packages and source revisions. The model file check includes corrected SHA-256 values for cyto3 and StarDist.
- The two Core03 routes use separate directories, support relative paths in CELESTA and produce comparable spatial tables. The complete workflow can select any of the seven methods. Automatic selection uses only methods with results for every comparison field.
- The extraction step rejects inadvertent overlaps. The mask merge preserves large nuclear and cell identifiers. Optional comparison, paired mask import and background subtraction are covered by explicit examples.
- Recomputed all 21 COMET breast predictions and their field scores under Linux. The optional paired assessment uses fluorescence images without appended mask planes. The Core03 comparison, TwI masks and ImmuNet measurements have dedicated checks in `benchmark/verify_tutorial.py`.
- New diagnostics describe tissue overlap, sensitivity to filtering, marker expression and spatial variation among unassigned cells. Scripts reproduce the tutorial figures from the workflow outputs and published data.

For scope, execution settings and limitations see [REPRODUCIBILITY.md](docs/REPRODUCIBILITY.md). This is a release candidate. No manuscript, reviewer correspondence, proprietary slide or model weights are part of the release.
