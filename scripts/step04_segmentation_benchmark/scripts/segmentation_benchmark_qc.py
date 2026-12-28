#!/usr/bin/env python3
"""Step 04: summarize and optionally compare segmentation masks."""

import argparse
import csv
import json
import re
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import tifffile
from pyometiff import OMETIFFReader
from skimage.measure import label as connected_labels
import pandas as pd
from skimage.segmentation import find_boundaries


def parse_args():
    p = argparse.ArgumentParser(
        description="Summarize labeled segmentation masks and generate optional method-comparison QC.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument("--mask_dir", action="append", required=True, help="Mask set as label=path. May be repeated.")
    p.add_argument("--image_dir", default=None, help="Optional mirrored image directory for overlay QC.")
    p.add_argument("--output_dir", required=True, help="Output directory for summary tables and plots.")
    p.add_argument("--reference_label", default=None, help="Optional mask label to use as binary reference for Dice/IoU.")
    p.add_argument("--file_pattern", default="*.tif*", help="Mask glob pattern.")
    p.add_argument("--max_files", type=int, default=None, help="Optional per-method file limit for smoke tests.")
    p.add_argument("--overlay_channel", default=None, help="OME channel name for overlays. The first channel is used if omitted.")
    return p.parse_args()


def parse_mask_dirs(values):
    parsed = []
    for item in values:
        if "=" not in item:
            raise ValueError(f"--mask_dir must use label=path format: {item}")
        label, path = item.split("=", 1)
        if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*",label) or any(x[0].casefold()==label.casefold() for x in parsed):
            raise ValueError("Require distinct simple method labels")
        parsed.append((label, Path(path).resolve()))
    return parsed


def get_channel_names(meta):
    if isinstance(meta, dict) and meta.get("channel_names"):
        return list(meta["channel_names"])
    channels = meta.get("Channels", {}) if isinstance(meta, dict) else {}
    if isinstance(channels, dict) and channels:
        triples = []
        for k, v in channels.items():
            cid = str(v.get("ID", k))
            m = re.search(r"(\d+)$", cid)
            triples.append((int(m.group(1)) if m else 0, v.get("Name", str(k))))
        return [x[1] for x in sorted(triples)]
    return []


def read_image_channel(path, channel_name):
    if channel_name is None:
        arr = tifffile.imread(path)
        return arr[0] if arr.ndim == 3 else arr
    arr, meta, _ = OMETIFFReader(fpath=path).read()
    names = get_channel_names(meta)
    lookup = {str(n).casefold(): i for i, n in enumerate(names)}
    if channel_name.casefold() not in lookup:
        raise ValueError(f"Unknown overlay channel {channel_name!r} in {path}")
    return arr[lookup[channel_name.casefold()]]


def instance_geometry(mask):
    """One row per positive ID. Compaction avoids allocation by maximum label."""
    if mask.ndim!=2 or mask.dtype.kind not in "iu" or mask.min()<0:
        raise ValueError("Expected nonnegative 2-D integer labels")
    flat=mask.ravel()
    pos=np.flatnonzero(flat)
    ids,ix,area=np.unique(flat[pos],return_inverse=True,return_counts=True)
    cc=connected_labels(mask,background=0,connectivity=2).ravel()[pos]
    sizes=np.bincount(cc)
    lookup=np.zeros(len(sizes),dtype=np.int64)
    lookup[cc]=ix
    components=np.bincount(lookup[1:],minlength=len(ids))
    largest=np.zeros(len(ids),dtype=np.int64)
    np.maximum.at(largest,lookup[1:],sizes[1:])
    y,x=np.divmod(pos,mask.shape[1])
    cx=np.bincount(ix,weights=x)/area
    cy=np.bincount(ix,weights=y)/area
    at=mask[np.rint(cy).astype(int),np.rint(cx).astype(int)]
    return pd.DataFrame(dict(cell_id=ids,area=area,components=components,largest=largest,
        largest_fraction=largest/area,multi=components>1,outside_largest_10pct=10*(area-largest)>=area,
        centroid_x=cx,centroid_y=cy,centroid_label=at,centroid_out=at!=ids,centroid_other=(at!=ids)&(at>0)))

def summarize_mask(path, label, root):
    mask = np.squeeze(tifffile.imread(path))
    if mask.ndim != 2:
        raise ValueError(f"Expected 2D mask, got {mask.shape}: {path}")
    geom = instance_geometry(mask)
    areas = geom.area.to_numpy(dtype=float)
    fg = mask > 0
    row = {
        "method": label,
        "relative_path": str(path.relative_to(root)),
        "mask_path": str(path),
        "height": int(mask.shape[0]),
        "width": int(mask.shape[1]),
        "foreground_pixels": int(np.count_nonzero(fg)),
        "coverage_fraction": float(np.count_nonzero(fg) / fg.size),
        "cell_count": int(len(geom)),
        "multi_component_ids": int(geom.multi.sum()),
        "centroid_outside_ids": int(geom.centroid_out.sum()),
        "centroid_inside_other_ids": int(geom.centroid_other.sum()),
        "outside_largest_10pct_ids": int(geom.outside_largest_10pct.sum()),
        "area_median": float(np.nanmedian(areas)) if areas.size else np.nan,
        "area_mean": float(np.nanmean(areas)) if areas.size else np.nan,
        "area_p05": float(np.nanpercentile(areas, 5)) if areas.size else np.nan,
        "area_p95": float(np.nanpercentile(areas, 95)) if areas.size else np.nan,
    }
    return row, mask, geom


def dice_iou(mask_a, mask_b):
    a = mask_a > 0
    b = mask_b > 0
    inter = int(np.count_nonzero(a & b))
    denom = int(np.count_nonzero(a) + np.count_nonzero(b))
    union = int(np.count_nonzero(a | b))
    return {
        "dice_foreground": float(2 * inter / denom) if denom else np.nan,
        "iou_foreground": float(inter / union) if union else np.nan,
    }


def save_overlay(image, mask, out_png):
    out_png.parent.mkdir(parents=True, exist_ok=True)
    p1, p99 = np.nanpercentile(image, [1, 99])
    shown = np.clip((image - p1) / max(p99 - p1, 1e-6), 0, 1)
    boundary = find_boundaries(mask, mode="outer")
    fig, ax = plt.subplots(figsize=(5, 5), dpi=180)
    ax.imshow(shown, cmap="gray")
    ax.imshow(np.ma.masked_where(~boundary, boundary), cmap="autumn", alpha=0.9)
    ax.axis("off")
    fig.savefig(out_png, bbox_inches="tight", pad_inches=0)
    plt.close(fig)


def find_matching_image(image_root, relative_mask_path, method=""):
    candidates = [image_root / relative_mask_path]
    rel_parent = relative_mask_path.parent
    stem = relative_mask_path.stem
    for suffix in [f"_{method}_cell_mask", f"_{method}_mask", "_cellsam_mask", "_cell_mask", "_mask", "_tissue_mask"]:
        if stem.endswith(suffix):
            candidates.append(image_root / rel_parent / f"{stem[:-len(suffix)]}.tiff")
            candidates.append(image_root / rel_parent / f"{stem[:-len(suffix)]}.tif")
    for path in candidates:
        if path.exists():
            return path
    return None


def write_csv(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    keys = sorted({k for row in rows for k in row})
    with open(path, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=keys)
        writer.writeheader()
        writer.writerows(rows)


def main():
    args = parse_args()
    mask_dirs = parse_mask_dirs(args.mask_dir)
    out = Path(args.output_dir).resolve()
    qc_dir = out / "qc"
    out.mkdir(parents=True, exist_ok=True)
    qc_dir.mkdir(parents=True, exist_ok=True)
    image_root = Path(args.image_dir).resolve() if args.image_dir else None

    summaries = []
    masks_by_rel = {}
    for label, root in mask_dirs:
        files = sorted(root.rglob(args.file_pattern))
        if not files: raise ValueError(f"No masks for {label}")
        if args.max_files:
            files = files[: args.max_files]
        for path in files:
            try:
                row, mask, geom = summarize_mask(path, label, root)
                dest=out/"geometry"/label/Path(row["relative_path"]+".csv")
                dest.parent.mkdir(exist_ok=True,parents=True)
                geom.to_csv(dest,index=False)
                summaries.append(row)
                masks_by_rel.setdefault(row["relative_path"], {})[label] = mask
                if image_root:
                    image_path = find_matching_image(image_root, Path(row["relative_path"]), label)
                    if image_path is not None:
                        image = read_image_channel(image_path, args.overlay_channel)
                        save_overlay(image, mask, qc_dir / label / Path(row["relative_path"]).with_suffix(".png"))
            except Exception as exc:
                summaries.append({"method": label, "mask_path": str(path), "status": "failed", "error": repr(exc)})

    if any(row.get("status")=="failed" for row in summaries): raise ValueError(str(summaries))
    comparisons = []
    if args.reference_label:
        for rel, method_masks in masks_by_rel.items():
            ref = method_masks.get(args.reference_label)
            if ref is None:
                continue
            for label, mask in method_masks.items():
                if label == args.reference_label:
                    continue
                row = {"relative_path": rel, "reference": args.reference_label, "method": label}
                row.update(dice_iou(ref, mask))
                comparisons.append(row)

    if args.reference_label and not comparisons: raise ValueError("No matched references")
    write_csv(out / "segmentation_mask_summary.csv", summaries)
    if comparisons:
        write_csv(out / "segmentation_binary_overlap.csv", comparisons)
    (out / "step04_summary.json").write_text(
        json.dumps(
            {"mask_sets": [x[0] for x in mask_dirs], "mask_files": len(summaries), "comparisons": len(comparisons)},
            indent=2,
        ),
        encoding="utf-8",
    )


if __name__ == "__main__":
    main()
