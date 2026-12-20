# COMET TMA 1.0.0-rc.8

This tag publishes the audited COMET-TMA-1.0.0-rc.8 protocol source and its reproducibility evidence.

This candidate includes the selective segmentation installer fixes, fresh environment checks for Cellpose, StarDist, MEDIAR, InstanSeg and the evaluator, and the documented CelloType downloader limitation.

## Start here

- [Protocol README](README.md)
- [Installation](docs/INSTALL.md)
- [Public benchmark design](benchmark/PUBLIC_DESIGN.md)
- [Cross-platform transfer checks](benchmark/transfer/README.md)
- [Source and use terms](NOTICE.md)
- [SHA-256 manifest](SHA256SUMS.txt)

Run the offline checks after installing the image environment described in `docs/INSTALL.md`.

```bash
python benchmark/offline.py
python benchmark/tonsil.py --check
python benchmark/qa_tables.py --check
python benchmark/transfer/offline.py
python benchmark/transfer/crosscheck.py
```

The public crop replay requires the image environment, R, CellSAM, the matching CellSAM v1.1 weights and an activated CELESTA installation.

```bash
source "$ENVROOT/images/Scripts/activate"
export CELLSAM_PYTHON_BIN="$ENVROOT/cellsam/Scripts/python.exe"
python examples/core03/replay.py --output ../crop --bash "C:/Program Files/Git/bin/bash.exe"
python examples/core03/compare.py ../crop
```

The release archive is [COMET-TMA-1.0.0-rc.8.zip](release-assets/COMET-TMA-1.0.0-rc.8.zip). Its SHA-256 is recorded in [COMET-TMA-1.0.0-rc.8.sha256](release-assets/COMET-TMA-1.0.0-rc.8.sha256). The review bundle, manuscript files and internal author checklist remain in the submission workspace and are not part of this public code repository.

## Scope

The public evidence includes COMET breast boundary references, Aguado tonsil whole-cell comparisons, ImmuNet sampled-point T/B checks, Pan-M marker checks and TwI lung tissue comparisons. Results are benchmark evidence for the documented inputs and settings. They do not establish universal accuracy for every panel, tissue or cell type.
