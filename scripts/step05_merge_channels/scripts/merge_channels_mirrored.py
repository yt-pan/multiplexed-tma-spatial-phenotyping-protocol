#!/usr/bin/env python3
"""
Step 05: merge raw core channels, tissue masks, CellSAM masks,
boundary channels, and dye-subtracted marker channels.
"""

import argparse
import csv
import json
import os
import re
import sys
import copy
from pathlib import Path

import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import numpy as np
import tifffile
from joblib import Parallel, delayed
from pyometiff import OMETIFFReader, OMETIFFWriter
from scipy.ndimage import binary_dilation
from skimage.segmentation import find_boundaries
from tqdm import tqdm


DEFAULT_DYE_MAP = {
    "CD31": "TRITC", "CD4": "Cy5", "CD45RO": "Cy5", "FOXP3": "Cy5",
    "Ki67": "TRITC", "CD86": "Cy5", "GZMB": "Cy5", "CD8a": "Cy5",
    "CD11c": "Cy5", "CD66b": "TRITC", "CD74": "Cy5", "CD11b": "TRITC",
    "CD20": "Cy5", "CD163": "Cy5", "CD68": "Cy5", "CD56": "Cy5",
    "CD16": "Cy5", "HLADR": "Cy5", "CD21": "Cy5", "CD45": "Cy5",
}

TISSUE_PNG_CHANNELS = {"r": "Cy5", "g": "TRITC", "b": "DAPI"}
CELL_PNG_CHANNELS = {"r": "BLANK", "g": "CD45", "b": "DAPI"}


def parse_args():
    p = argparse.ArgumentParser(
        description="Merge raw core images, tissue masks, cell masks, boundaries, and bg-sub channels.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument("--raw_core_dir", required=True, help="Root directory containing Step 1 raw per-core TIFFs.")
    p.add_argument("--tissue_dir", required=True, help="Root directory containing Step 2 outputs.")
    p.add_argument("--cell_mask_dir", required=True, help="Root directory containing Step 3 CellSAM mask TIFFs.")
    p.add_argument("--output_dir", required=True, help="Root directory for augmented OME-TIFF outputs.")
    p.add_argument("--qc_dir", default=None, help="Root directory for overlay QC images and manifests.")
    p.add_argument("--dye_map_json", default=None, help="Optional JSON mapping marker names to dye channels.")
    p.add_argument("--file_pattern", default="*.tif*", help="Raw core TIFF glob pattern.")
    p.add_argument("--no_recursive", action="store_true", help="Only process files directly under raw_core_dir.")
    p.add_argument("--max_files", type=int, default=None, help="Optional maximum number of raw core files to process.")
    p.add_argument("--n_workers", type=int, default=0, help="Number of workers. 0 means all allocated CPUs.")
    p.add_argument("--boundary_pixel_width", type=int, default=5, help="Boundary width in pixels for masks and overlays.")
    p.add_argument("--tissue_mask_channel", default="tissue_mask", help="Channel name for tissue mask in full-stack Step 2 TIFFs.")
    p.add_argument("--cell_mask_suffix", default="cellsam_mask.tiff", help="Suffix for Step 3 cell mask files.")
    p.add_argument("--dry_run", action="store_true", help="Validate file matching without writing augmented TIFFs.")
    return p.parse_args()


def get_allocated_cpus():
    try:
        return len(os.sched_getaffinity(0))
    except AttributeError:
        for var in ["LSB_DJOB_NUMPROC", "SLURM_CPUS_PER_TASK", "NSLOTS"]:
            if var in os.environ:
                try:
                    return int(os.environ[var])
                except Exception:
                    pass
        return os.cpu_count() or 1


def discover_tiffs(root, pattern, recursive=True):
    root = Path(root)
    glob_pattern = "**/" + pattern if recursive else pattern
    return sorted(
        p for p in root.glob(glob_pattern)
        if p.is_file()
        and not re.search(r"(mask|qc|overlay|boundary)", p.stem, re.IGNORECASE)
    )


def get_ordered_channel_names(meta):
    names = meta.get("channel_names")
    if names and isinstance(names, (list, tuple)):
        return list(names)
    ch = meta.get("Channels")
    if isinstance(ch, dict) and ch:
        triples = []
        for k, v in ch.items():
            name = v.get("Name", str(k))
            cid = v.get("ID", "")
            m = re.search(r"(\d+)$", str(cid))
            idx = int(m.group(1)) if m else None
            triples.append((idx, name))
        if all(t[0] is not None for t in triples):
            triples.sort(key=lambda x: x[0])
        return [x[1] for x in triples]
    return [f"Ch_{i}" for i in range(int(meta.get("SizeC", 0)))]


def rebuild_channels_metadata_preserve(meta, final_names):
    meta_new = copy.deepcopy(meta)
    original = meta.get("Channels", {})
    name_to_entry = {}
    if isinstance(original, dict):
        for k, v in original.items():
            name_to_entry[v.get("Name", str(k))] = v
    ch_dict = {}
    for i, name in enumerate(final_names):
        entry = dict(name_to_entry.get(name, {}))
        entry["Name"] = name
        entry["SamplesPerPixel"] = entry.get("SamplesPerPixel", 1)
        entry["ID"] = f"Channel:{i}"
        ch_dict[str(i)] = entry
    meta_new["Channels"] = ch_dict
    meta_new["channel_names"] = list(final_names)
    return meta_new


def pick_target_dtype(src_dtype):
    src_dtype = np.dtype(src_dtype)
    if src_dtype.kind == "i":
        return np.int32 if src_dtype.itemsize > 4 else src_dtype
    if src_dtype.kind == "u":
        return np.uint32 if src_dtype.itemsize > 4 else src_dtype
    if src_dtype.kind == "f":
        return np.float32 if src_dtype.itemsize > 4 else src_dtype
    return np.uint16


def transform_to_rgb_space(data, gamma=1.0):
    arr = np.asarray(data, dtype=np.float64)
    p1, p99 = np.nanpercentile(arr, 5), np.nanpercentile(arr, 99)
    if not np.isfinite(p1) or not np.isfinite(p99) or p1 >= p99:
        return np.zeros(arr.shape, dtype=np.uint8)
    scaled = np.clip((np.clip(arr, p1, p99) - p1) / (p99 - p1), 0, 1)
    return np.rint(np.power(scaled, 1.0 / gamma) * 255).astype(np.uint8)


def generate_boundary(mask, width):
    if mask.ndim == 3:
        mask = np.squeeze(mask)
    base = find_boundaries(mask, mode="thin").astype(np.uint8)
    iterations = (width - 1) // 2 if width > 1 else 0
    if iterations > 0:
        base = binary_dilation(base, iterations=iterations)
    return (base.astype(np.uint8) * 255)


def safe_subtract_clip_zero(src, dye, out_dtype):
    work = src.astype(np.float64, copy=False) - dye.astype(np.float64, copy=False)
    neg_mask = work < 0
    neg_count = int(np.count_nonzero(neg_mask))
    work[neg_mask] = 0
    if np.issubdtype(out_dtype, np.integer):
        info = np.iinfo(out_dtype)
        work = np.clip(np.rint(work), info.min, info.max)
    return work.astype(out_dtype, copy=False), neg_count, int(work.size)


def name_to_index(names):
    return {str(name).lower(): i for i, name in enumerate(names)}


def load_tiff_stack(path):
    reader = OMETIFFReader(fpath=path)
    arr, meta, _ = reader.read()
    if arr.ndim != 3:
        raise ValueError(f"Expected CYX stack, got {arr.shape}: {path}")
    return arr, meta


def find_tissue_mask(raw_path, raw_root, tissue_root, tissue_mask_channel):
    rel = raw_path.relative_to(raw_root)
    same_name = tissue_root / rel
    stem_mask = tissue_root / rel.parent / f"{raw_path.stem}_tissue_mask.tiff"
    if stem_mask.exists():
        return tifffile.imread(stem_mask), str(stem_mask), "standalone"
    if same_name.exists():
        try:
            arr, meta = load_tiff_stack(same_name)
            names = get_ordered_channel_names(meta or {})
            idx = name_to_index(names)
            key = tissue_mask_channel.lower()
            ch_i = idx.get(key, arr.shape[0] - 1)
        except Exception:
            arr = tifffile.imread(same_name)
            if arr.ndim != 3:
                raise
            ch_i = arr.shape[0] - 1
        return arr[ch_i], str(same_name), f"channel:{ch_i}"
    raise FileNotFoundError(f"No tissue mask found for {raw_path.name}")


def find_cell_mask(raw_path, raw_root, cell_root, suffix):
    rel = raw_path.relative_to(raw_root)
    candidates = [
        cell_root / rel.parent / f"{raw_path.stem}_{suffix}",
        cell_root / rel.parent / f"{raw_path.stem}_cellsam_mask.tiff",
        cell_root / rel.parent / f"{raw_path.stem}.tiff",
    ]
    for p in candidates:
        if p.exists():
            return tifffile.imread(p), str(p)
    raise FileNotFoundError(f"No cell mask found for {raw_path.name}")


def visualize_overlay(image_array, channel_names, mask, out_png, channel_map, boundary_width):
    out_png.parent.mkdir(parents=True, exist_ok=True)
    idx = name_to_index(channel_names)
    rgb = np.zeros((*mask.shape[-2:], 3), dtype=np.float32)
    color_i = {"r": 0, "g": 1, "b": 2}
    for color, name in channel_map.items():
        if name.upper() == "BLANK":
            continue
        ci = idx.get(name.lower())
        if ci is not None:
            rgb[:, :, color_i[color]] = transform_to_rgb_space(image_array[ci]) / 255.0
    boundary = generate_boundary(mask, boundary_width) > 0
    fig, ax = plt.subplots(1, 1, figsize=(5, 5))
    ax.imshow(rgb)
    ax.imshow(boundary, cmap=mcolors.ListedColormap(["none", "red"]), alpha=1)
    ax.axis("off")
    plt.tight_layout()
    plt.savefig(out_png, dpi=200, bbox_inches="tight", pad_inches=0)
    plt.close(fig)


def load_dye_map(path):
    if not path:
        return dict(DEFAULT_DYE_MAP)
    with open(path, "r", encoding="utf-8") as f:
        return json.load(f)


def process_one(raw_path, raw_root, tissue_root, cell_root, output_root, qc_root, args, dye_map):
    rel = raw_path.relative_to(raw_root)
    out_path = output_root / rel
    qc_dir = qc_root / rel.parent / raw_path.stem
    try:
        core_arr, core_meta = load_tiff_stack(raw_path)
        target_dtype = pick_target_dtype(core_arr.dtype)
        core_arr = core_arr.astype(target_dtype, copy=False)
        orig_names = get_ordered_channel_names(core_meta)

        tissue_mask, tissue_source, tissue_mode = find_tissue_mask(raw_path, raw_root, tissue_root, args.tissue_mask_channel)
        cell_mask, cell_source = find_cell_mask(raw_path, raw_root, cell_root, args.cell_mask_suffix)
        tissue_mask = np.squeeze(tissue_mask)
        cell_mask = np.squeeze(cell_mask)

        if tissue_mask.shape != core_arr.shape[-2:] or cell_mask.shape != core_arr.shape[-2:]:
            raise ValueError(
                f"Mask shape mismatch. image={core_arr.shape[-2:]}, tissue={tissue_mask.shape}, cell={cell_mask.shape}"
            )

        if args.dry_run:
            return {
                "input_path": str(raw_path),
                "output_path": str(out_path),
                "status": "dry_run_ok",
                "tissue_source": tissue_source,
                "tissue_mode": tissue_mode,
                "cell_source": cell_source,
            }, []

        tissue_boundary = generate_boundary(tissue_mask, args.boundary_pixel_width).astype(target_dtype, copy=False)
        cell_boundary = generate_boundary(cell_mask, args.boundary_pixel_width).astype(target_dtype, copy=False)
        new_channels = [
            tissue_mask.astype(target_dtype, copy=False)[None, ...],
            tissue_boundary[None, ...],
            cell_mask.astype(target_dtype, copy=False)[None, ...],
            cell_boundary[None, ...],
        ]
        v2_stack = np.vstack([core_arr, *new_channels])
        v2_names = list(orig_names) + ["tissue_mask", "tissue_boundary", "cell_mask", "cell_boundary"]
        idx = name_to_index(v2_names)

        bg_channels = []
        bg_names = []
        stats = []
        for marker, dye in dye_map.items():
            mi = idx.get(str(marker).lower())
            di = idx.get(str(dye).lower())
            if mi is None or di is None:
                continue
            sub, neg_count, total_px = safe_subtract_clip_zero(v2_stack[mi], v2_stack[di], target_dtype)
            bg_channels.append(sub[None, ...])
            bg_names.append(f"{marker}_bgsubv1")
            stats.append({
                "core_file": raw_path.name,
                "marker": marker,
                "dye": dye,
                "negatives": neg_count,
                "total_pixels": total_px,
                "percent_negative": neg_count / total_px if total_px else 0,
            })

        final_stack = np.vstack([v2_stack, *bg_channels]) if bg_channels else v2_stack
        final_names = v2_names + bg_names
        final_meta = rebuild_channels_metadata_preserve(core_meta, final_names)

        out_path.parent.mkdir(parents=True, exist_ok=True)
        writer = OMETIFFWriter(
            fpath=out_path,
            dimension_order="CYX",
            array=final_stack,
            metadata=final_meta,
        )
        writer.write()

        visualize_overlay(core_arr, orig_names, tissue_mask, qc_dir / f"{raw_path.stem}_tissue_overlay.png", TISSUE_PNG_CHANNELS, args.boundary_pixel_width)
        visualize_overlay(core_arr, orig_names, cell_mask, qc_dir / f"{raw_path.stem}_cell_overlay.png", CELL_PNG_CHANNELS, args.boundary_pixel_width)

        return {
            "input_path": str(raw_path),
            "output_path": str(out_path),
            "status": "ok",
            "tissue_source": tissue_source,
            "tissue_mode": tissue_mode,
            "cell_source": cell_source,
            "output_channels": len(final_names),
        }, stats
    except Exception as exc:
        return {
            "input_path": str(raw_path),
            "output_path": str(out_path),
            "status": "failed",
            "error": repr(exc),
        }, []


def write_csv(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        path.write_text("", encoding="utf-8")
        return
    keys = sorted({k for row in rows for k in row.keys()})
    with open(path, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=keys)
        writer.writeheader()
        writer.writerows(rows)


def main():
    args = parse_args()
    raw_root = Path(args.raw_core_dir).resolve()
    tissue_root = Path(args.tissue_dir).resolve()
    cell_root = Path(args.cell_mask_dir).resolve()
    output_root = Path(args.output_dir).resolve()
    qc_root = Path(args.qc_dir).resolve() if args.qc_dir else output_root / "qc"
    output_root.mkdir(parents=True, exist_ok=True)
    qc_root.mkdir(parents=True, exist_ok=True)

    dye_map = load_dye_map(args.dye_map_json)
    raw_files = discover_tiffs(raw_root, args.file_pattern, recursive=not args.no_recursive)
    if args.max_files:
        raw_files = raw_files[: args.max_files]
    n_workers = args.n_workers if args.n_workers > 0 else get_allocated_cpus()

    print(f"Found {len(raw_files)} raw core TIFFs.")
    print(f"Using {n_workers} workers. dry_run={args.dry_run}")
    results = Parallel(n_jobs=n_workers)(
        delayed(process_one)(p, raw_root, tissue_root, cell_root, output_root, qc_root, args, dye_map)
        for p in tqdm(raw_files, desc="Step05 merge")
    )
    manifest = []
    bg_rows = []
    for row, stats in results:
        manifest.append(row)
        bg_rows.extend(stats)
    write_csv(qc_root / "step05_merge_manifest.csv", manifest)
    write_csv(qc_root / "bg_subtraction_summary.csv", bg_rows)
    summary = {
        "total": len(manifest),
        "ok": sum(1 for r in manifest if r.get("status") == "ok"),
        "dry_run_ok": sum(1 for r in manifest if r.get("status") == "dry_run_ok"),
        "failed": sum(1 for r in manifest if r.get("status") == "failed"),
    }
    (qc_root / "step05_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(summary)
    if summary["failed"]:
        sys.exit(1)


if __name__ == "__main__":
    main()
