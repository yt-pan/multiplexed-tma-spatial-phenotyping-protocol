"""Run one segmentation backend on one image. Heavy packages are imported lazily."""

from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path

import numpy as np
import tifffile

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from segmentation_methods import load_image, validate_mask


def percentile_scale(x: np.ndarray) -> np.ndarray:
    x = np.asarray(x, dtype=float)
    positive = x[np.isfinite(x) & (x > 0)]
    if positive.size == 0:
        return np.zeros(x.shape, dtype=np.float32)
    lo, hi = np.percentile(positive, [1, 99.8])
    return np.clip((x - lo) / max(hi - lo, 1e-8), 0, 1).astype(np.float32)


def predict(method: str, nuclear: np.ndarray, support: np.ndarray, args, instanseg_target: str = "cells") -> np.ndarray:
    image = np.stack([percentile_scale(nuclear), percentile_scale(support)], axis=-1)
    if method == "watershed":
        from scipy import ndimage as ndi
        from skimage import feature, filters, morphology, segmentation
        nuc = filters.gaussian(image[..., 0], 1.5)
        marker = filters.gaussian(image[..., 1], 1.5)
        binary = morphology.remove_small_objects(nuc > filters.threshold_otsu(nuc), min_size=args.min_size)
        peaks = feature.peak_local_max(ndi.distance_transform_edt(binary), min_distance=args.min_distance,
                                       exclude_border=False, labels=binary)
        seeds = np.zeros(binary.shape, dtype=np.int32)
        seeds[tuple(peaks.T)] = np.arange(1, len(peaks) + 1)
        return segmentation.watershed(marker - nuc, seeds, mask=binary)
    if method == "cellpose_sam":
        from cellpose import models
        model = models.CellposeModel(gpu=args.device.startswith("cuda"), pretrained_model=args.checkpoint or "cpsam")
        return model.eval(image, channel_axis=-1, normalize=True, diameter=None,
                          flow_threshold=0.4, cellprob_threshold=0.0, batch_size=args.batch_size)[0]
    if method == "cellpose":
        from cellpose import models
        if not hasattr(models, "Cellpose"):
            raise RuntimeError("The non-SAM Cellpose backend requires Cellpose 3.x with models.Cellpose. Use cellpose_sam for Cellpose 4.x.")
        model_type = args.checkpoint or args.model_name
        model = models.Cellpose(gpu=args.device.startswith("cuda"), model_type=model_type)
        masks = model.eval(image, channels=[1, 2], diameter=None, normalize=True)[0]
        return masks
    if method == "stardist":
        from csbdeep.utils import normalize
        from stardist.models import StarDist2D
        model = StarDist2D.from_pretrained(args.model_name)
        labels, _ = model.predict_instances(normalize(nuclear), axes="YX")
        return labels
    if method == "instanseg":
        import torch
        from instanseg import InstanSeg
        model_name = args.model_name if args.model_name != "2D_versatile_fluo" else "fluorescence_nuclei_and_cells"
        model = InstanSeg(model_type=model_name, device=args.device)
        instanseg_image = np.stack([image[..., 0], image[..., 1], image[..., 1]], axis=0)
        tensor = torch.from_numpy(instanseg_image).float()
        result = model.eval_medium_image(tensor, pixel_size=args.pixel_size, target=instanseg_target)
        if isinstance(result, tuple):
            result = result[0]
        return result.detach().cpu().numpy() if hasattr(result, "detach") else np.asarray(result)
    if method == "mediar":
        import importlib.util
        if not args.mediar_root:
            raise ValueError("MEDIAR requires --mediar-root with the source and weights")
        root = args.mediar_root.resolve()
        old = os.getcwd()
        try:
            os.chdir(root)
            sys.path.insert(0, str(root))
            spec = importlib.util.spec_from_file_location("mediar_app", root / "src/mediar/app.py")
            mediar_app = importlib.util.module_from_spec(spec)
            spec.loader.exec_module(mediar_app)
            # MEDIAR is a three-channel model. The two COMET channels are retained and the support channel is repeated.
            return mediar_app.predict(np.stack([percentile_scale(nuclear), percentile_scale(support), percentile_scale(support)], axis=-1))
        finally:
            os.chdir(old)
    if method == "cellsam":
        from types import SimpleNamespace
        import torch
        # Only permit the published v1.2 files before enabling PyTorch compatibility.
        from segmentation_methods import verified_cellsam
        args.checkpoint = str(verified_cellsam(args.checkpoint))
        original_torch_load = torch.load
        def trusted_torch_load(*load_args, **load_kwargs):
            load_kwargs.setdefault("weights_only", False)
            return original_torch_load(*load_args, **load_kwargs)
        torch.load = trusted_torch_load
        from cellSAM import cellsam_pipeline
        sys.path.insert(0, str(HERE))
        from cellsam_segment_mirrored import checked_predict, load_cellsam_input
        model_path = args.checkpoint
        if args.input_has_tissue_mask:
            options = SimpleNamespace(nuclear_index=args.nuclear_index, membrane_index=args.support_index,
                                      tissue_mask_index=args.tissue_mask_index, input_has_tissue_mask_channel=True,
                                      use_tissue_mask_roi=True, tissue_bbox_padding=args.tissue_bbox_padding,
                                      min_tissue_pixels=args.min_tissue_pixels)
            loaded = load_cellsam_input(args.input, options)
            model_input = loaded["img"]
        else:
            # Match the tissue-aware loader and the public transfer benchmark.
            model_input = np.stack([np.zeros_like(nuclear), nuclear, support], axis=-1)
        result, _tiles = checked_predict(cellsam_pipeline, model_input, chunks=args.chunks, model_path=model_path,
                                         bbox_threshold=args.bbox_threshold, low_contrast_enhancement=False,
                                         swap_channels=False, use_wsi=True, gauge_cell_size=False,
                                         block_size=args.block_size, overlap=args.overlap, iou_depth=args.iou_depth,
                                         iou_threshold=args.iou_threshold)
        torch.load = original_torch_load
        if args.input_has_tissue_mask:
            result = np.squeeze(result)
            result[~loaded["tissue_crop"]] = 0
            full = np.zeros(loaded["full_shape"], dtype=np.uint32)
            ys, xs = loaded["bbox"]
            full[ys, xs] = result
            return full
        return result
    raise ValueError(f"No built-in backend for {method}")


def main() -> None:
    p = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument("--method", required=True)
    p.add_argument("--input", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--nucleus-output", type=Path, help="Optional second label image. InstanSeg writes a paired nuclei mask here.")
    p.add_argument("--nuclear-index", type=int, default=0)
    p.add_argument("--support-index", type=int, default=1)
    p.add_argument("--device", default="cpu")
    p.add_argument("--checkpoint")
    p.add_argument("--model-name", default="2D_versatile_fluo")
    p.add_argument("--pixel-size", type=float, help="Acquisition spacing in micrometres per pixel")
    p.add_argument("--min-size", type=int, default=20)
    p.add_argument("--min-distance", type=int, default=6)
    p.add_argument("--batch-size", type=int, default=4)
    p.add_argument("--mediar-root", type=Path)
    p.add_argument("--chunks", type=int, default=256)
    p.add_argument("--block-size", type=int, default=400)
    p.add_argument("--overlap", type=int, default=56)
    p.add_argument("--iou-depth", type=int, default=56)
    p.add_argument("--iou-threshold", type=float, default=0.5)
    p.add_argument("--bbox-threshold", type=float, default=0.2)
    p.add_argument("--input-has-tissue-mask", action="store_true")
    p.add_argument("--tissue-mask-index", type=int, default=-1)
    p.add_argument("--tissue-bbox-padding", type=int, default=64)
    p.add_argument("--min-tissue-pixels", type=int, default=100)
    args = p.parse_args()
    if args.method == "instanseg" and (args.pixel_size is None or not 0 < args.pixel_size < float("inf")):
        p.error("Provide a positive --pixel-size in micrometres per pixel")
    nuclear, support, _ = load_image(args.input, args.nuclear_index, args.support_index)
    mask = validate_mask(predict(args.method, nuclear, support, args), nuclear.shape)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    tifffile.imwrite(args.output, mask, metadata={"axes": "YX"})
    if args.nucleus_output:
        if args.method != "instanseg":
            raise ValueError(f"{args.method} does not provide a nuclear mask. Supply one with --nucleus-mask-dir or use an external paired-mask method.")
        nucleus = validate_mask(predict(args.method, nuclear, support, args, instanseg_target="nuclei"), nuclear.shape)
        args.nucleus_output.parent.mkdir(parents=True, exist_ok=True)
        tifffile.imwrite(args.nucleus_output, nucleus, metadata={"axes": "YX"})


if __name__ == "__main__":
    main()
