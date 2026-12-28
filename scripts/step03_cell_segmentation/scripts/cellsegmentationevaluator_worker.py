"""Adapter for the historical CellSegmentationEvaluator/SimpleCSE package."""

from __future__ import annotations

import argparse
import json
import tempfile
from pathlib import Path

import numpy as np
import tifffile


def relabel_contiguous(mask: np.ndarray) -> np.ndarray:
    """Convert arbitrary positive instance IDs to the evaluator's 1..N format."""
    if mask.ndim != 2 or mask.dtype.kind not in "iu" or int(mask.min()) < 0:
        raise ValueError("Expected a nonnegative two-dimensional integer label image.")
    result = np.zeros(mask.shape, dtype=np.uint32)
    ids = np.unique(mask[mask > 0])
    for new_id, old_id in enumerate(ids, start=1):
        result[mask == old_id] = new_id
    return result


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--image", type=Path, required=True)
    p.add_argument("--exclude-channel", type=int, help="Remove an appended tissue label from the fluorescence stack.")
    p.add_argument("--cell-mask", type=Path, required=True)
    p.add_argument("--nucleus-mask", type=Path)
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--pixel-size", type=float, help="Acquisition spacing in micrometres per pixel")
    args = p.parse_args()
    if (args.pixel_size is None or not 0 < args.pixel_size < float("inf")):
        p.error("Provide a positive --pixel-size in micrometres per pixel")
    if not args.nucleus_mask:
        raise ValueError("CellSegmentationEvaluator requires both a cell mask and a nuclear mask")
    from aicsimageio import AICSImage
    import CellSegmentationEvaluator.single_method_eval as cse_module
    from CellSegmentationEvaluator.functions import (
        flatten_dict, get_matched_fraction, get_matched_masks, get_pixel_area, thresholding,
    )
    # CellSegmentationEvaluator 1.5.17 calls these helpers without importing
    # them. Bind the package functions into its module namespace so the
    # documented evaluator can run without modifying the installed package.
    cse_module.get_matched_fraction = get_matched_fraction
    cse_module.get_matched_masks = get_matched_masks
    cse_module.get_pixel_area = get_pixel_area
    cse_module.thresholding = thresholding
    cse_module.flatten_dict = flatten_dict
    from pint import UnitRegistry
    cse_module.UnitRegistry = UnitRegistry
    single_method_eval = cse_module.single_method_eval

    cell = relabel_contiguous(np.squeeze(tifffile.imread(args.cell_mask)))
    nucleus = relabel_contiguous(np.squeeze(tifffile.imread(args.nucleus_mask)))
    if cell.shape != nucleus.shape or cell.ndim != 2:
        raise ValueError("Cell and nucleus masks must be matching 2-D label images")
    with tempfile.TemporaryDirectory(prefix="comet_cse_") as temp:
        mask_path = Path(temp) / "paired_mask.tiff"
        tifffile.imwrite(mask_path, np.stack([cell, nucleus]), ome=True, photometric="minisblack",
                          metadata={"axes": "CYX", "Channel": {"Name": ["Cell", "Nucleus"]}})
        image = AICSImage(args.image)
        if image.shape[0] != 1 or image.shape[2] != 1 or image.shape[-2:] != cell.shape:
            raise ValueError("Expected one fluorescence plane per channel aligned with the label images.")
        if args.exclude_channel is not None:
            raw = image.get_image_data("CYX", T=0, Z=0)
            if not np.isin(raw[args.exclude_channel], (0, 1)).all():
                raise ValueError("The tissue channel must contain binary labels.")
            data = np.delete(raw, args.exclude_channel, axis=0)
            fluorescence = Path(temp) / "fluorescence.ome.tiff"
            tifffile.imwrite(fluorescence, data, ome=True, photometric="minisblack",
                             metadata={"axes": "CYX", "PhysicalSizeX": args.pixel_size, "PhysicalSizeY": args.pixel_size})
            image = AICSImage(fluorescence)
        mask = AICSImage(mask_path)
        image_record = {"path": str(args.image.parent), "name": args.image.name, "img": image,
                        "data": image.get_image_data(), "pixelsizes": image.physical_pixel_sizes}
        mask_record = {"path": str(mask_path.parent), "name": mask_path.name, "img": mask,
                       "data": mask.get_image_data()}
        result = single_method_eval(image_record, mask_record, [], args.output.parent,
                                    bz=0, unit="micrometer", pixelsizex=args.pixel_size, pixelsizey=args.pixel_size)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2, allow_nan=True) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
