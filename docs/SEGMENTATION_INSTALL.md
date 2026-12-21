# Segmentation environments and masks

Follow [Installation](INSTALL.md#install-additional-cell-segmentation-methods) to install a subset or all models. For runnable examples and expected output, see [Segmentation comparison](SEGMENTATION_BENCHMARK.md).

## Which masks does each method produce?

| Method | Model or implementation | Output used for measurement |
|---|---|---|
| CellSAM | v1.2, `cellsam_general.pt` | Cell labels |
| Cellpose-SAM | 4.0.2, `cpsam` | Cell labels |
| Cellpose | 3.1.1.1, `cyto3` | Cell labels |
| StarDist | 0.9.1, `2D_versatile_fluo` | Nuclear instances used as cell proxies |
| MEDIAR | Source revision `0c936141`, both weights | Cell labels |
| InstanSeg | 0.1.2, fluorescence model 0.1.1 | Cell and nuclear labels |
| Seeded watershed | scikit-image | DAPI-defined instances separated with marker contrast |

CellSAM receives an empty first plane, nuclear signal and CD45. MEDIAR and InstanSeg receive nuclear signal and two copies of the CD45 plane. Repeating a channel supplies the expected array shape without adding a second marker. The source revisions and model checksums are in `docs/segmentation_methods.json`. StarDist uses only the nuclear channel. The other methods also receive CD45. CD45 highlights leukocytes and may provide little contrast around epithelial or stromal cells. In Core03, the CellSAM option crops to the padded tissue region and clears predictions outside the mask. The other methods in this comparison have no such clipping step. The breast comparison below evaluates the entire annotated field for every method.


See [external masks](SEGMENTATION_BENCHMARK.md#use-external-masks) for the import commands and filename conventions.
