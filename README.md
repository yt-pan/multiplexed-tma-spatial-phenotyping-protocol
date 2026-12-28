# COMET TMA spatial phenotyping · 1.0.0-rc.10

Analyse aligned multiplexed tissue microarrays from calibrated fluorescence images to single-cell intensities, CELESTA assignments and spatial coordinates.

[English tutorial](https://yt-pan.github.io/comet_website/) · [Linux installation](docs/INSTALL.md) · [Worked examples](examples/core03/README.md) · [Validation datasets](docs/VALIDATION_DATASETS.md) · [Reproduction record](docs/REPRODUCIBILITY.md)

## Analyse your own images

Start with [your own slide or cores](docs/OWN_DATA.md) after [installation](docs/INSTALL.md). See [inputs](docs/INPUT_DATA.md) and [outputs](docs/OUTPUTS.md) for the image and table formats. Select the tissue, nuclear and support channels for each panel. Supply a marker-to-background mapping only for matched controls. For multiple cores, `scripts/phenotype_cores.py` runs Steps 9–11 separately for each core.

Use the [Quickstart](docs/QUICKSTART.md) to check the installation and spatial export. The scripts under `examples/` and `benchmark/` target the named examples. The general workflow uses `scripts/`.

## Run the included tonsil crop

Use the Linux image and CELESTA environments from the installation guide. From the repository root, choose a new output path and let the command create it. The CPU example uses seeded watershed and the 15-marker signature.

```bash
mamba run -p "$HOME/.cache/comet-tma/envs/images" python examples/core03/replay.py \
  --output ../crop \
  --final-method watershed \
  --rscript "$HOME/.cache/comet-tma/envs/celesta/bin/Rscript"
```

The included crop is a 960 × 960 region of public COMET Core03. Expect 1,062 objects, 793 spatial rows and 79 unassigned cells. Open `../crop/summary.json`, `../crop/tissue_overlap.csv` and `../crop/spatial_phenotypes.csv`. A second, step-by-step route in the [tutorial](https://yt-pan.github.io/comet_website/tutorials/pipeline_steps.html) uses `../manual` and compares both runs. Background correction requires a matched control and is skipped for Core03.

## Compare methods

* [Segmentation setup](docs/SEGMENTATION_INSTALL.md) describes optional environments and model files. [Cell segmentation comparison](docs/SEGMENTATION_BENCHMARK.md) covers external labels, paired nuclear and cell masks, the seven methods and Step 4 selection.
* [Public comparisons](docs/VALIDATION_DATASETS.md) cover tissue masks on 32 TwI lung slides, cell outlines on three COMET breast fields and point annotations on 108 ImmuNet tiles. Results from these tasks have different denominators. Core03 has no independent cell annotations.
* [Additional analyses](benchmark/README.md) include pooled cell counts and other imaging panels. These are distinct from the field averages used to select a segmentation method.

### Check the published results offline

```bash
mamba run -p "$HOME/.cache/comet-tma/envs/images" python benchmark/offline.py
mamba run -p "$HOME/.cache/comet-tma/envs/images" python benchmark/tonsil.py --check
mamba run -p "$HOME/.cache/comet-tma/envs/images" python benchmark/qa_tables.py --check
mamba run -p "$HOME/.cache/comet-tma/envs/images" python benchmark/transfer/offline.py
mamba run -p "$HOME/.cache/comet-tma/envs/images" python benchmark/transfer/crosscheck.py
```

See [release notes](RELEASE.md), [attribution and terms](NOTICE.md) and the [submission checklist](docs/FINAL_SUBMISSION_CHECKLIST.md). Model weights and third-party archives remain external.
