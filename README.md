# COMET TMA · 1.0.0-rc.8
    
The primary example is public COMET Core03. The three annotated COMET breast fields provide a separate boundary reference. See [study design](benchmark/PUBLIC_DESIGN.md) for selection, exclusions and interpretation. Lung B1 is an optional execution record.

### Recalculate the public evidence without model weights

Run from this directory in the image environment. The first command checks segmentation and colorectal results. The second reassigns paired RNA coordinates to predicted masks. The third rebuilds the geometry, neighborhood, coordinate-refit, marker, class-level and focus summaries. The fourth checks the [external masks, markers, sampled T/B calls and tissue comparisons](benchmark/transfer/README.md).

    "$IM" benchmark/offline.py
    "$IM" benchmark/tonsil.py --check
    "$IM" benchmark/qa_tables.py --check
    "$IM" benchmark/transfer/offline.py

To exercise Step 1 with public data, run the following before the bundled crop example. Use a new destination for each command.

    "$IM" examples/core03/fetch.py core03.ome.tif
    "$IM" benchmark/check_extraction.py core03.ome.tif extracted


Companion to *Protocol for spatial phenotyping of multiplexed COMET tissue microarray images*. This release candidate contains the scripts used for the revised article, a 960 × 960 calibrated tonsil example, reference masks and cell tables, selected channels and labels for all six analyzed fields, model predictions and benchmark summaries. It is intended for research. The class names are candidate interpretations of marker patterns.

## Start here

1. Extract the entire Protocol folder and open a Bash shell there. Keep the folder structure intact. Verify its files with `sha256sum -c SHA256SUMS.txt` before running anything.
2. Follow [installation](docs/INSTALL.md). The offline benchmark uses the image environment alone. The regression suite also uses Rscript. The bundled Core03 image-to-table example uses the included seeded-watershed method and R with CELESTA. CellSAM is an optional final-segmentation method and requires its own checkpoint. The optional multi-method segmentation benchmark has separate environments listed in [the segmentation guide](docs/SEGMENTATION_INSTALL.md).
3. Use [the worked examples](examples/core03/README.md) for small, full-core and whole-slide runs. Use the [benchmark instructions](benchmark/README.md) to rerun predictions and phenotype checks.

~~~bash
export COMET_TMA_ENV_ROOT="${COMET_TMA_ENV_ROOT:-$HOME/.cache/comet-tma/envs}"
export IM="$COMET_TMA_ENV_ROOT/images/bin/python"
"$IM" benchmark/offline.py
"$IM" benchmark/figures.py benchmark/results ../redrawn
"$IM" tests/regression.py
"$IM" examples/core03/replay.py --output ../crop \
    --final-method watershed \
    --rscript "$COMET_TMA_ENV_ROOT/celesta/bin/Rscript"
~~~

Run these commands from the extracted Protocol directory using Python from the image environment. Each inference run requires a new output directory. Keep the outputs separate from the release. A normal run does not need changes to the scripts. Actual stage commands and stdout/stderr are written to numbered logs.

The following values are the expected output for the bundled tutorial route.
The full-core and B1 commands are optional runs and do not have a fixed summary
in this table because their output depends on the selected segmentation method.

| Input | Shape in pixels (Y × X) | Tissue pixels | Instances | Rows after QC | Algorithmic Unknown |
|---|---:|---:|---:|---:|---:|
| Bundled Core03 region | 960 × 960 | 844,226 | 1,062 | 793 | 79 |

The original B1 slide must be obtained from its provider. No B1 images, masks or
per-cell measurements are redistributed here.

## Contents and status

- [Reproducibility and limits](docs/REPRODUCIBILITY.md) describes supported inputs, controls and measured behavior.
- [Source attribution and permissions](NOTICE.md) identifies the data and model providers. A public release DOI and a new software license have not been assigned.
- The entry point in examples/core03/replay.py defines the supported command sequence. Its JSON configurations, signature CSVs, coordinate table and metadata maps are part of the release. The scripts under scripts/ expose individual operations using --help for Python commands. Step 9 uses Python. Steps 10 and 11 use R.
- Step 7 automatically discovers all non-mask intensity channels in the merged OME-TIFF when no channel subset is supplied. The Core03 route therefore carries DAPI and all 15 protein channels into Step 8, while Step 9 selects all 15 signature markers for CELESTA. Explicit channel arguments remain available for an intentional subset.
- The ImmuNet transfer route retains DAPI and all five panel markers, CD3, FOXP3, CD20, CD45RO and CD8. CELESTA uses `benchmark/transfer/immunet_signature.csv` with four T-cell subtypes and B cells before the reported T/B collapse. The compact ImmuNet tables in this release are marked as archived legacy CellSAM results until the full validation is rerun with v1.2.
- Step 3 is the optional cell-segmentation benchmark. Step 4 is final cell segmentation. The selected methods, environments, checkpoint records, ground-truth metrics and CellSegmentationEvaluator requirements are documented in [the segmentation guide](docs/SEGMENTATION_INSTALL.md).
- Version 1.0.0-rc.4 added an optional per-marker scale at Step 9 and external comparisons with public image and annotation pairs. See [transfer checks](benchmark/transfer/README.md) for the two-class signature, limitations and rerun commands.
- Version 1.0.0-rc.6 added the optional Step 3 multi-method cell-segmentation benchmark, ground-truth and CellSegmentationEvaluator metrics, method-specific provenance, and Step 4 reuse or completion of benchmark masks.
- Version 1.0.0-rc.7 added selective segmentation-environment installation and the ordinary Cellpose checkpoint record.
- Version 1.0.0-rc.8 makes the selector executable from any working directory, checks external command failures, installs MEDIAR from its public source, pins the StarDist runtime compatibility set, records the method and checkpoint provenance, and updates CellSAM to the tested v1.2 source and weights.
- Version 1.0.0-rc.3 added mandatory core identifiers, file accounting, geometric checks and spatial sensitivity analyses. The public extraction test and RNA cross-tabulations remain available. The previous candidate added streamed dearraying, explicit panel choices, tissue selection snapshots, checked CellSAM tile handling, label-preserving merges, strict cohort joins, seeded mixture fitting, immutable reference tables and offline evaluation. The upstream [project](https://github.com/yt-pan/multiplexed-tma-spatial-phenotyping-protocol) predates this archive. Use the included files for this revision.

## Using another input

Follow [input safeguards](examples/core03/README.md#input-safeguards) and [extended comparisons](benchmark/EXTENDED.md). The two replay profiles are for fixed public or provider examples. They do not automatically infer a panel for a new tissue.
