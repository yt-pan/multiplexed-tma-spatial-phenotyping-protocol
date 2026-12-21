# Cell segmentation comparison

Step 3 compares CellSAM, Cellpose-SAM, Cellpose, StarDist, MEDIAR, InstanSeg
and seeded watershed on tissue-selected images. The full installation
instructions, label-file format, nuclear-mask requirements, metrics and
external-mask interface are in [`SEGMENTATION_INSTALL.md`](SEGMENTATION_INSTALL.md).

The comparison writes `segmentation_manifest.csv`, `metrics.csv` and
`segmentation_provenance.json`. InstanSeg can write both a whole-cell and a
nuclear label image. The other methods write a whole-cell label image. Supply
matching nuclear labels with `--nucleus-mask-dir` or
`--precomputed-nucleus` before requesting `CellSegmentationEvaluator` metrics.

Step 4 reuses complete whole-cell and nuclear masks from Step 3 when available,
or computes the missing inputs. Step 5 accepts the resulting directories with
`--cell_mask_dir` and optional `--nucleus_mask_dir`, then writes named
`cell_mask` and, when supplied, `nucleus_mask` channels to the merged OME-TIFF.

## Public comparison inputs and marker choice

The release comparison uses the three public COMET breast fields `NS22`,
`NS58` and `NS93`, with 1,434 reference cells in total. Every method uses
the same two-channel input, nuclear signal at channel 0 and CD45 at channel 1.
CD45 is the common surface-marker channel for this comparison. The primary
compact results are in `benchmark/results/validation_primary/comet_breast/`.

The full comparison was run on all three fields. Mean metrics across fields are
shown below.

| Method | Precision | Recall | Instance F1 | Mean IoU | Panoptic quality | Foreground Dice | Foreground IoU |
|---|---:|---:|---:|---:|---:|---:|---:|
| Cellpose-SAM | 0.568 | 0.654 | 0.608 | 0.665 | 0.405 | 0.729 | 0.577 |
| InstanSeg | 0.527 | 0.692 | 0.594 | 0.667 | 0.396 | 0.732 | 0.578 |
| CellSAM | 0.474 | 0.682 | 0.558 | 0.663 | 0.370 | 0.748 | 0.598 |
| MEDIAR | 0.627 | 0.358 | 0.451 | 0.670 | 0.303 | 0.597 | 0.427 |
| StarDist | 0.367 | 0.453 | 0.405 | 0.626 | 0.254 | 0.643 | 0.475 |
| Cellpose | 0.537 | 0.210 | 0.289 | 0.639 | 0.183 | 0.403 | 0.259 |
| Seeded watershed | 0.250 | 0.279 | 0.262 | 0.628 | 0.165 | 0.631 | 0.463 |

The chart groups results by metric and separates the seven methods. InstanSeg
also completed the paired-mask evaluator run. Its quality scores for NS22,
NS58 and NS93 were 2.666, 2.707 and 3.115.

## Choose the method for Step 4

When a complete benchmark contains ground-truth F1 rows, Step 4 can select the
method with the highest mean instance F1 and reuse its masks.

```bash
bash scripts/step04_segmentation_benchmark/run_step04_cell_segmentation.sh \
  --input-dir ../run/02_tissue/Slide \
  --output-dir ../run/04_cells \
  --final-method auto \
  --reuse-from ../run/03_benchmark \
  --metrics none
```

For the public COMET fields this selects Cellpose-SAM. Choose a method manually
when reference labels are unavailable, as in the Core03 crop.

## Core03 without ground truth

The bundled Core03 crop has no independent cell-level annotation. The complete
seven-method run therefore records whole-cell masks, cell counts and provenance
with `metrics=none`. InstanSeg supplies both whole-cell and nuclear masks for
this crop. Passing those paired masks to CellSegmentationEvaluator gives a
reference-free quality assessment. The completed run gave a QualityScore of
1.2519 and a fraction of matched cells and nuclei of 0.9070. This evaluator
score describes mask consistency and does not replace a ground-truth F1 or IoU.
