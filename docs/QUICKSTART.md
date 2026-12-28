# Quickstart

Check that you can process an image, measure individual cells, assign phenotypes and export spatial coordinates. After [installation](https://yt-pan.github.io/comet_website/installation.html), run the commands from the protocol directory. The checks use the CPU and the image analysis and CELESTA environments. No additional images or model weights are needed.

## Check the installation

Run both test suites. They check core extraction, channel selection, mask handling, segmentation method selection, marker measurements and cell identifiers. They also test background subtraction with synthetic images.

```bash
export R_SCRIPT_BIN="$HOME/.cache/comet-tma/envs/celesta/bin/Rscript"
mamba run -p "$HOME/.cache/comet-tma/envs/images" python tests/regression.py
mamba run -p "$HOME/.cache/comet-tma/envs/images" python tests/segmentation_regression.py
```

Both suites should finish with `OK`. If either fails, check the first error before processing images. Make sure `R_SCRIPT_BIN` points to the R installation that contains CELESTA.

## Run the pipeline on a test image

The supplied Core03 crop serves as a small test input. The command starts with an individual core, segments tissue and cells, measures marker intensities, filters cells, runs CELESTA and exports the results. It uses seeded watershed and skips the optional method comparison and background assessment. Use a new output directory. If you already ran this example in `../crop`, continue with the export check.

```bash
mamba run -p "$HOME/.cache/comet-tma/envs/images" python examples/core03/replay.py \
  --output ../crop \
  --final-method watershed \
  --rscript "$HOME/.cache/comet-tma/envs/celesta/bin/Rscript"
```

For your own data, follow [Analyse your own images](https://yt-pan.github.io/comet_website/tutorials/own_data.html) to specify the image, marker panel, segmentation method and signature matrix. The script above reads the supplied example and its settings.

## Check the spatial export

Each retained cell should have one phenotype record and one position. Cells labelled `Unknown` should still be present. The following check matches rows by identifier, compares the assigned phenotypes and centroid coordinates, and prints the number of cells in your run. Replace `../crop` with your results directory if you used the same [output layout](https://yt-pan.github.io/comet_website/reference/outputs.html) for another image.

```bash
mamba run -p "$HOME/.cache/comet-tma/envs/images" python - ../crop <<'PY'
from pathlib import Path
import sys
import numpy as np
import pandas as pd

root = Path(sys.argv[1])
def table(path, key):
    data = pd.read_csv(root / path, dtype=str, keep_default_na=False)
    assert len(data) and data[key].str.strip().ne("").all(), f"Empty table or missing ID in {path}"
    return data.set_index(key, verify_integrity=True).sort_index()

cells = table("08_qc/filtered_singlecell.csv", "unique_cell_id")
types = table("10_celesta/celesta_cell_assignments.csv", "cell_id")
export = table("11_export/scope_input.csv", "CellID")
assert cells.index.equals(types.index), "Cell IDs differ between Steps 8 and 10"
assert cells.index.equals(export.index), "Cell IDs differ between Steps 8 and 11"
assert export["Celltype"].equals(types["Final cell type"]), "Phenotypes differ between Steps 10 and 11"
xy = export[["X", "Y"]].to_numpy(float)
assert np.isfinite(xy).all(), "Missing or invalid coordinates in Step 11"
np.testing.assert_allclose(xy, cells[["centroid_x", "centroid_y"]].to_numpy(float))
print(len(cells), "cells verified")
PY
```

If identifiers differ, check that all three tables come from the same core, segmentation and filtering run. If coordinates differ, confirm that Step 11 used `centroid_x` for X and `centroid_y` for Y in pixels.

Inspect the tissue and cell outlines on the fluorescence image before interpreting the phenotypes. Agreement between tables confirms that the export preserved the measurements. Segmentation and cell-type accuracy require separate assessment.

## Check the supplied validation results (optional)

These commands recalculate measurements from the packaged data and check saved predictions against the analysis records. They run independently of the test image and do not repeat model inference.

```bash
mamba run -p "$HOME/.cache/comet-tma/envs/images" python benchmark/offline.py
mamba run -p "$HOME/.cache/comet-tma/envs/images" python benchmark/tonsil.py --check
mamba run -p "$HOME/.cache/comet-tma/envs/images" python benchmark/qa_tables.py --check
mamba run -p "$HOME/.cache/comet-tma/envs/images" python benchmark/transfer/offline.py
mamba run -p "$HOME/.cache/comet-tma/envs/images" python benchmark/transfer/crosscheck.py
```

To generate new predictions, see [tissue segmentation](https://yt-pan.github.io/comet_website/tutorials/tissue.html), [cell segmentation comparison](https://yt-pan.github.io/comet_website/tutorials/segmentation.html) and [cell phenotyping](https://yt-pan.github.io/comet_website/tutorials/phenotyping.html).
