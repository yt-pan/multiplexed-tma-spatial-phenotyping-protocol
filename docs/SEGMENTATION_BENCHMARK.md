# Cell segmentation comparison

Step 3 compares CellSAM, Cellpose-SAM, Cellpose, StarDist, MEDIAR, InstanSeg
and seeded watershed on the tissue-selected images. The full installation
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
CD45 is the common surface-marker channel for this comparison. The generated
whole-cell labels and the InstanSeg nuclear labels are in
`benchmark/results/methods_cd45/`, with run manifests in its `run_records/`
subdirectory. The primary metric table is `benchmark/results/scores.csv`.
