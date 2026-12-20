"""Adapter for the historical CellSegmentationEvaluator/SimpleCSE package."""

from __future__ import annotations

import argparse
import json
import tempfile
from pathlib import Path

import numpy as np
import tifffile


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--image", type=Path, required=True)
    p.add_argument("--cell-mask", type=Path, required=True)
    p.add_argument("--nucleus-mask", type=Path)
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--pixel-size", type=float, default=0.28)
    args = p.parse_args()
    if not args.nucleus_mask:
        raise ValueError("CellSegmentationEvaluator requires both a cell mask and a nuclear mask")
    from aicsimageio import AICSImage
    from CellSegmentationEvaluator.single_method_eval import single_method_eval

    cell = np.squeeze(tifffile.imread(args.cell_mask)).astype(np.uint32, copy=False)
    nucleus = np.squeeze(tifffile.imread(args.nucleus_mask)).astype(np.uint32, copy=False)
    if cell.shape != nucleus.shape or cell.ndim != 2:
        raise ValueError("Cell and nucleus masks must be matching 2-D label images")
    with tempfile.TemporaryDirectory(prefix="comet_cse_") as temp:
        mask_path = Path(temp) / "paired_mask.tiff"
        tifffile.imwrite(mask_path, np.stack([cell, nucleus]), ome=True, photometric="minisblack",
                          metadata={"axes": "CYX", "Channel": {"Name": ["Cell", "Nucleus"]}})
        image = AICSImage(args.image)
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
