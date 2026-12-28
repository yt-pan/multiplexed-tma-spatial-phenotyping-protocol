# Segmentation environments and masks

Follow [Installation](INSTALL.md#install-additional-cell-segmentation-methods) to install a subset or all models. For runnable examples, see [your own images](OWN_DATA.md) and [segmentation comparison](SEGMENTATION_BENCHMARK.md).

## Which masks does each method produce?

| Method | Model or implementation | Output used for measurement |
|---|---|---|
| CellSAM | v1.2, `cellsam_general.pt` | Cell labels |
| Cellpose-SAM | 4.0.2, `cpsam` | Cell labels |
| Cellpose | 3.1.1.1, `cyto3` | Cell labels |
| StarDist | 0.9.1, `2D_versatile_fluo` | Nuclear instances used as cell proxies |
| MEDIAR | Source revision `0c936141`, both weights | Cell labels |
| InstanSeg | 0.1.2, fluorescence model 0.1.1 | Cell and nuclear labels |
| Seeded watershed | scikit-image | Instances defined by nuclear staining and separated using marker contrast |

Set `--nuclear-index` to the nuclear stain and `--support-index` to a channel that highlights the cells of interest. StarDist predicts nuclei from the nuclear channel alone. The other methods also use the selected marker. CellSAM receives a blank plane, the nuclear signal and the marker. MEDIAR and InstanSeg receive the nuclear signal and two copies of the marker plane. The repeated plane supplies the required number of channels. For InstanSeg and CellSegmentationEvaluator, set `--pixel-size` to the acquisition spacing in µm per pixel.

See [external masks](SEGMENTATION_BENCHMARK.md#use-external-masks) for import commands and filename conventions.
