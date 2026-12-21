# COMET TMA 1.0.0-rc.8

The `release/1.0.0-rc.8` branch provides the audited COMET-TMA-1.0.0-rc.8 protocol source and its reproducibility evidence.

The CellSAM analyses use v1.2 with the general checkpoint. The ImmuNet analysis fits CELESTA with CD3, FOXP3, CD20, CD45RO and CD8 before grouping T-cell subtypes for scoring.

This candidate includes the selective segmentation installer fixes and fresh environment checks for Cellpose, StarDist, MEDIAR, InstanSeg and the evaluator.

## Start here

- [Protocol README](README.md)
- [Installation](docs/INSTALL.md)
- [Public benchmark design](benchmark/PUBLIC_DESIGN.md)
- [Cross-platform transfer checks](benchmark/transfer/README.md)
- [Source and use terms](NOTICE.md)
- [SHA-256 manifest](SHA256SUMS.txt)
- [Final submission checklist](docs/FINAL_SUBMISSION_CHECKLIST.md)

Run the offline checks after installing the image environment described in `docs/INSTALL.md`.

```bash
export COMET_TMA_ENV_ROOT="${COMET_TMA_ENV_ROOT:-$HOME/.cache/comet-tma/envs}"
export IM="$COMET_TMA_ENV_ROOT/images/bin/python"
"$IM" benchmark/offline.py
"$IM" benchmark/tonsil.py --check
"$IM" benchmark/qa_tables.py --check
"$IM" benchmark/transfer/offline.py
"$IM" benchmark/transfer/crosscheck.py
```

The public crop replay uses the included seeded-watershed baseline and the
CELESTA environment. CellSAM v1.2 remains an optional segmentation method when
its checkpoint is available.

```bash
export COMET_TMA_ENV_ROOT="${COMET_TMA_ENV_ROOT:-$HOME/.cache/comet-tma/envs}"
export IM="$COMET_TMA_ENV_ROOT/images/bin/python"
"$IM" examples/core03/replay.py --output ../crop \
  --final-method watershed \
  --rscript "$COMET_TMA_ENV_ROOT/celesta/bin/Rscript"
```

The release archive is [COMET-TMA-1.0.0-rc.8.zip](release-assets/COMET-TMA-1.0.0-rc.8.zip). Its SHA-256 is recorded in [COMET-TMA-1.0.0-rc.8.sha256](release-assets/COMET-TMA-1.0.0-rc.8.sha256). The review bundle, manuscript files and internal author checklist remain in the submission workspace and are not part of this public code repository.

## Scope

The public evidence includes COMET breast boundary references, Aguado tonsil whole-cell comparisons, ImmuNet sampled-point T/B checks, Pan-M marker checks and TwI lung tissue comparisons. Results are benchmark evidence for the documented inputs and settings. They do not establish universal accuracy for every panel, tissue or cell type.
