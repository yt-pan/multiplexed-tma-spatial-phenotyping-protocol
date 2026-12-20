# Optional cell-segmentation benchmark and final segmentation

The workflow now exposes the optional benchmark before the final segmentation.
The benchmark is Step 3. Final cell segmentation is Step 4.

## Step 3

Use one or more method IDs. `all` expands to CellSAM, Cellpose-SAM, Cellpose,
StarDist, MEDIAR, InstanSeg, CelloType and the seeded watershed baseline.

```bash
bash scripts/step03_cell_segmentation/run_step03_segmentation_benchmark.sh \
  --input-dir step02_tissue/Slide \
  --output-dir step03_benchmark \
  --methods cellsam,cellpose_sam,cellpose,stardist,mediar,instanseg,cellotype \
  --sample-fraction 0.10 \
  --ground-truth-dir annotations \
  --metrics both \
  --method-python cellsam="C:/Users/you/miniconda3/envs/cellsam/python.exe" \
  --method-python cellpose_sam="C:/Users/you/miniconda3/envs/cellpose/python.exe" \
  --method-python cellpose="C:/Users/you/miniconda3/envs/cellpose-legacy/python.exe" \
  --method-python stardist="C:/Users/you/miniconda3/envs/stardist/python.exe" \
  --continue-on-error
```

The selection is deterministic for a fixed seed. A full run is requested by
omitting `--sample-size` and `--sample-fraction`. Ground-truth files are paired
by relative path first and by the source stem as a fallback. The manifest
records the input hash, output hash, method record, backend interpreter, and
the settings used for the run. F1, precision, recall, PQ, instance Dice and
binary foreground IoU are reported for matched ground-truth labels.

When an annotation is absent, use `--metrics cse` with the Python interpreter
that contains `CellSegmentationEvaluator`. The historical package record in
this workspace is 1.5.17. `--metrics internal` is a lightweight reference-free
QC option that can be added later to a run without changing the segmentation
masks. It is not a substitute for a CSE quality score.

Cellpose uses the non-SAM `cyto3` model from Cellpose 3.x. Keep it in a separate
environment from Cellpose-SAM because Cellpose 4.x exposes the SAM model API and
does not provide the legacy `models.Cellpose` class. The runner fails clearly if
the selected interpreter is Cellpose 4.x.

MEDIAR is supported through its local Python package and model directory when
`--mediar-root` points to the directory containing `weights/main_model.pth` and
`weights/sub_model.pth`. CelloType is exposed as an external command backend,
because its official checkpoint choice determines the expected channel contract
and class vocabulary. The public repository provides `download.py` and
versioned SHA-256 records for the available checkpoints. Install the official
Python 3.8/Linux environment, download a matching checkpoint, and supply either
`--method-command cellotype=...` or `--precomputed cellotype=...`. The command
must create the output path represented by `{output}`. A run cannot silently
label a missing backend as a successful comparison. See
[`SEGMENTATION_INSTALL.md`](SEGMENTATION_INSTALL.md) for selective installation.

For InstanSeg fluorescence images, set `--instanseg-model-name
fluorescence_nuclei_and_cells`. The retained local model is version 0.1.1. The
runner asks it for the `cells` target and records the selected model name in the
run command and provenance.

## Step 4

Select the method for the final pipeline. A complete Step 3 result is reused
pixel-for-pixel. A partial Step 3 result is reused for covered inputs and the
missing inputs are processed by the selected method.

```bash
bash scripts/step04_segmentation_benchmark/run_step04_cell_segmentation.sh \
  --input-dir step02_tissue/Slide \
  --output-dir step04_cells \
  --final-method cellsam \
  --reuse-from step03_benchmark \
  --method-python cellsam="C:/Users/you/miniconda3/envs/cellsam/python.exe" \
  --checkpoint "C:/models/cellsam_base_v1.1.pt"
```

The final masks are written as `<source>_<method>_cell_mask.tiff`. Existing
Step 5 merge scripts can use these masks by passing the final method directory
as the cell-mask directory. Every final output has a manifest entry that says
whether it was reused or computed during Step 4.

## Method records

The authoritative method table is [`segmentation_methods.json`](segmentation_methods.json).
The registry records fixed hashes for the retained CellSAM, Cellpose-SAM, StarDist, MEDIAR and InstanSeg checkpoints, the ordinary Cellpose `cyto3` model file observed in the pinned Cellpose 3.x environment, and the official CelloType checkpoint options. The runner records the supplied
path and observed SHA-256 whenever a checkpoint is supplied, which prevents a
missing historical record from being replaced by an inferred version.

