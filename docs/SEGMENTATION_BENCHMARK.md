# Optional cell-segmentation benchmark and final segmentation

This compatibility page points to the current public guide. The installation,
method matrix, Mamba commands, metric definitions, expected outputs and frozen
public comparison are maintained in [`SEGMENTATION_INSTALL.md`](SEGMENTATION_INSTALL.md).

```bash
less docs/SEGMENTATION_INSTALL.md
```

Step 3 writes `segmentation_manifest.csv`, `metrics.csv` and
`segmentation_provenance.json`. It supports CellSAM, Cellpose-SAM, Cellpose,
StarDist, MEDIAR, InstanSeg, CelloType and seeded watershed. Step 4 reuses
complete matching masks or fills the missing inputs from a partial Step 3 run.
