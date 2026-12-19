#!/usr/bin/env python3
"""Step 06: generate marker/dye/background-subtraction QC panels."""

import argparse
import csv
import json
import os
import re
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from joblib import Parallel, delayed
from pyometiff import OMETIFFReader
from tqdm import tqdm


DEFAULT_DYE_MAP = {
    "CD31": "TRITC", "CD4": "Cy5", "CD45RO": "Cy5", "FOXP3": "Cy5",
    "Ki67": "TRITC", "CD86": "Cy5", "GZMB": "Cy5", "CD8a": "Cy5",
    "CD11c": "Cy5", "CD66b": "TRITC", "CD74": "Cy5", "CD11b": "TRITC",
    "CD20": "Cy5", "CD163": "Cy5", "CD68": "Cy5", "CD56": "Cy5",
    "CD16": "Cy5", "HLADR": "Cy5", "CD21": "Cy5", "CD45": "Cy5",
}


def parse_args():
    p = argparse.ArgumentParser(
        description="Create background-subtraction QC panels from Step 05 augmented OME-TIFFs.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument("--input_dir", required=True, help="Step 05 augmented OME-TIFF root.")
    p.add_argument("--output_dir", required=True, help="Step 06 output root.")
    p.add_argument("--dye_map_json", default=None, help="Optional marker-to-dye JSON.")
    p.add_argument("--markers", default=None, help="Comma-separated marker subset. Default: all markers in dye map.")
    p.add_argument("--file_pattern", default="*.tif*", help="Input TIFF glob.")
    p.add_argument("--max_files", type=int, default=None, help="Optional file limit for smoke tests.")
    p.add_argument("--n_workers", type=int, default=0, help="Worker count. 0 means all allocated CPUs.")
    p.add_argument("--sample_pixels", type=int, default=500000, help="Maximum pixels sampled per histogram.")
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


def get_ordered_channel_names(meta):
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
    return [f"Ch_{i}" for i in range(int(meta.get("SizeC", 0)))] if isinstance(meta, dict) else []


def load_dye_map(path):
    if path:
        return json.loads(Path(path).read_text(encoding="utf-8"))
    return dict(DEFAULT_DYE_MAP)


def display_range(img):
    lo, hi = np.nanpercentile(img, [1, 95])
    if not np.isfinite(lo) or not np.isfinite(hi) or lo >= hi:
        lo, hi = float(np.nanmin(img)), float(np.nanmax(img))
    if lo >= hi:
        hi = lo + 1.0
    return float(lo), float(hi)


def sample_flat(img, max_n):
    flat = np.asarray(img).ravel()
    if flat.size > max_n:
        rng = np.random.default_rng(0)
        flat = flat[rng.choice(flat.size, size=max_n, replace=False)]
    return flat[np.isfinite(flat)]


def save_panel(core_id, marker, dye, marker_img, dye_img, bg_img, out_png, sample_pixels):
    out_png.parent.mkdir(parents=True, exist_ok=True)
    m_lo, m_hi = display_range(marker_img)
    d_lo, d_hi = display_range(dye_img)
    b_lo, b_hi = display_range(bg_img)
    fig, axes = plt.subplots(2, 3, figsize=(12, 7), dpi=220)
    fig.suptitle(f"{core_id} | {marker} background subtraction ({dye})", fontsize=11)
    for ax, img, title, lo, hi in [
        (axes[0, 0], dye_img, f"Dye: {dye}", d_lo, d_hi),
        (axes[0, 1], marker_img, f"Raw marker: {marker}", m_lo, m_hi),
        (axes[0, 2], bg_img, f"Background-subtracted: {marker}", b_lo, b_hi),
    ]:
        ax.imshow(img, cmap="gray", vmin=lo, vmax=hi)
        ax.set_title(title)
        ax.axis("off")
    for ax, img, title, color in [
        (axes[1, 0], dye_img, "Dye histogram", "tab:blue"),
        (axes[1, 1], marker_img, "Raw marker histogram", "tab:orange"),
        (axes[1, 2], bg_img, "Background-subtracted histogram", "tab:green"),
    ]:
        vals = sample_flat(img, sample_pixels)
        if vals.size:
            upper = np.nanpercentile(vals, 99.9)
            vals = vals[vals <= upper]
        ax.hist(vals, bins=128, color=color, alpha=0.85)
        ax.set_title(title)
        ax.set_xlabel("Intensity")
        ax.set_ylabel("Pixels")
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(out_png, bbox_inches="tight")
    plt.close(fig)


def process_one(path, input_root, output_root, dye_map, markers, sample_pixels):
    rows = []
    try:
        arr, meta, _ = OMETIFFReader(fpath=path).read()
        names = get_ordered_channel_names(meta)
        idx = {str(n).lower(): i for i, n in enumerate(names)}
        rel = path.relative_to(input_root)
        core_id = path.stem
        for marker in markers:
            dye = dye_map.get(marker)
            raw_key = marker.lower()
            dye_key = str(dye).lower()
            bg_key = f"{marker}_bgsubv1".lower()
            row = {"input_path": str(path), "relative_path": str(rel), "marker": marker, "dye": dye}
            if raw_key not in idx or dye_key not in idx or bg_key not in idx:
                row["status"] = "missing_channel"
                rows.append(row)
                continue
            marker_img = arr[idx[raw_key]]
            dye_img = arr[idx[dye_key]]
            bg_img = arr[idx[bg_key]]
            out_png = output_root / "qc_panels" / rel.parent / f"{core_id}_{marker}_bgsub_qc.png"
            save_panel(core_id, marker, dye, marker_img, dye_img, bg_img, out_png, sample_pixels)
            row.update(
                {
                    "status": "ok",
                    "panel_path": str(out_png),
                    "raw_p95": float(np.nanpercentile(marker_img, 95)),
                    "dye_p95": float(np.nanpercentile(dye_img, 95)),
                    "bgsub_p95": float(np.nanpercentile(bg_img, 95)),
                    "bgsub_zero_fraction": float(np.count_nonzero(bg_img == 0) / bg_img.size),
                }
            )
            rows.append(row)
    except Exception as exc:
        rows.append({"input_path": str(path), "status": "failed", "error": repr(exc)})
    return rows


def write_csv(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    keys = sorted({k for row in rows for k in row})
    with open(path, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=keys)
        writer.writeheader()
        writer.writerows(rows)


def main():
    args = parse_args()
    input_root = Path(args.input_dir).resolve()
    output_root = Path(args.output_dir).resolve()
    output_root.mkdir(parents=True, exist_ok=True)
    dye_map = load_dye_map(args.dye_map_json)
    markers = [m.strip() for m in args.markers.split(",")] if args.markers else list(dye_map.keys())
    files = sorted(input_root.rglob(args.file_pattern))
    files = [p for p in files if not re.search(r"(mask|overlay|qc|boundary)", p.stem, re.IGNORECASE)]
    if not files or not markers: raise ValueError("Provide images and calibrated pairs for Step 06, or skip it")
    if args.max_files:
        files = files[: args.max_files]
    n_workers = args.n_workers if args.n_workers > 0 else get_allocated_cpus()
    results = Parallel(n_jobs=n_workers)(
        delayed(process_one)(p, input_root, output_root, dye_map, markers, args.sample_pixels)
        for p in tqdm(files, desc="Step06 background QC")
    )
    rows = [row for group in results for row in group]
    write_csv(output_root / "background_qc_manifest.csv", rows)
    summary = {
        "input_files": len(files),
        "markers_requested": len(markers),
        "panels_ok": sum(1 for r in rows if r.get("status") == "ok"),
        "missing_channel": sum(1 for r in rows if r.get("status") == "missing_channel"),
        "failed": sum(1 for r in rows if r.get("status") == "failed"),
    }
    (output_root / "step06_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(summary)
    if summary["panels_ok"]!=len(files)*len(markers) or summary["failed"]:
        raise SystemExit("Incomplete background QC. Check background_qc_manifest.csv.")


if __name__ == "__main__":
    main()
