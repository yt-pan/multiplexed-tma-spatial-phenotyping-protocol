#!/usr/bin/env python3
"""Step 07: extract cell-level marker and morphology features from augmented cores."""

import argparse
import csv
import html
import json
import os
import re
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
from joblib import Parallel, delayed
from pyometiff import OMETIFFReader
from skimage.measure import regionprops
from tqdm import tqdm


DEFAULT_AGG_SPECS = {
    "sum": {"top": None, "fn": "sum"},
    "mean": {"top": None, "fn": "mean"},
    "median": {"top": None, "fn": "median"},
    "top_50_mean": {"top": 0.50, "fn": "mean"},
    "top_50_median": {"top": 0.50, "fn": "median"},
    "top_30_mean": {"top": 0.30, "fn": "mean"},
    "top_30_median": {"top": 0.30, "fn": "median"},
    "top_70_mean": {"top": 0.70, "fn": "mean"},
    "top_70_median": {"top": 0.70, "fn": "median"},
}
ID_COLS = ["slide_id", "core_id", "cell_id", "unique_cell_id", "cell_area", "cell_circumference", "centroid_y", "centroid_x"]


def parse_args():
    p = argparse.ArgumentParser(
        description="Extract per-cell morphology, marker intensity, and BCV features from Step 05 augmented OME-TIFFs.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument("--input_dir", required=True, help="Step 05 augmented OME-TIFF root.")
    p.add_argument("--output_dir", required=True, help="Output directory for single-cell CSV files.")
    p.add_argument("--prefix", default="singlecell", help="Output CSV prefix.")
    p.add_argument("--dye_channels", default=None, help="Comma-separated channels to measure directly. If omitted with --protein_channels, all non-mask channels are discovered from the input OME-TIFFs.")
    p.add_argument("--protein_channels", default=None, help="Comma-separated background-subtracted marker names. If omitted with --dye_channels, all non-mask channels are discovered from the input OME-TIFFs.")
    p.add_argument("--aggregations", default=",".join(DEFAULT_AGG_SPECS.keys()), help="Comma-separated aggregation names.")
    p.add_argument("--n_sectors", type=int, default=16, help="Angular sectors used for BCV.")
    p.add_argument("--file_pattern", default="*.tif*", help="Input TIFF glob.")
    p.add_argument("--max_files", type=int, default=None, help="Optional file limit for smoke tests.")
    p.add_argument("--n_workers", type=int, default=0, help="Worker count. 0 means all allocated CPUs.")
    return p.parse_args()


TECHNICAL_CHANNEL_NAMES = {
    "cell_mask", "cell_boundary", "cell_outline",
    "nucleus_mask", "nucleus_boundary", "nucleus_outline",
    "tissue_mask", "tissue_boundary", "tissue_outline",
}


def discover_measurement_channels(input_root, file_pattern):
    """Return every image channel that can carry intensity measurements.

    The default must follow the actual merged image panel. Technical mask and
    boundary channels are excluded. Explicit channel arguments remain available
    for users who intentionally want a subset.
    """
    files = sorted(p for p in Path(input_root).rglob(file_pattern)
                   if p.is_file() and p.suffix.lower() in {".tif", ".tiff"})
    if not files:
        raise ValueError("No matching input TIFFs")
    try:
        names = get_ordered_channel_names(OMETIFFReader(fpath=files[0]).read()[1])
    except Exception as exc:
        raise ValueError(f"Unable to inspect input OME-TIFF channels. Incomplete feature extraction: {exc}") from exc
    selected = [
        name for name in names
        if name.casefold() not in TECHNICAL_CHANNEL_NAMES
    ]
    if not selected:
        raise ValueError("No intensity channels remain after excluding mask and boundary channels")
    if len(set(name.casefold() for name in selected)) != len(selected):
        raise ValueError("Duplicate measurement channel names in the merged OME-TIFF")
    return selected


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


def split_csv(value):
    return [x.strip() for x in value.split(",") if x.strip()]


def canonical_channel_name(value):
    """Decode numeric character references returned by the OME reader."""
    return re.sub(r"&?(#[0-9]+;|#[xX][0-9a-fA-F]+;)",
                  lambda m: html.unescape("&" + m.group(1)), str(value)).strip()


def get_ordered_channel_names(meta):
    if isinstance(meta, dict) and meta.get("channel_names"):
        return [canonical_channel_name(x) for x in meta["channel_names"]]
    channels = meta.get("Channels", {}) if isinstance(meta, dict) else {}
    if isinstance(channels, dict) and channels:
        triples = []
        for k, v in channels.items():
            cid = str(v.get("ID", k))
            m = re.search(r"(\d+)$", cid)
            triples.append((int(m.group(1)) if m else 0, canonical_channel_name(v.get("Name", str(k)))))
        return [x[1] for x in sorted(triples)]
    return [f"Ch_{i}" for i in range(int(meta.get("SizeC", 0)))] if isinstance(meta, dict) else []


def core_ids_from_path(path):
    slide_id = path.parent.name
    stem = path.stem
    core_id = stem.replace(f"{slide_id}_", "", 1) if stem.startswith(f"{slide_id}_") else stem
    return slide_id, core_id


def group_labels_and_values(labels, values):
    lab_flat = labels.ravel()
    val_flat = values.ravel()
    valid = lab_flat > 0
    if not np.any(valid):
        return np.array([], dtype=np.int64), np.array([], dtype=np.int64), np.array([], dtype=np.int64), np.array([], dtype=values.dtype)
    lab_v = lab_flat[valid]
    val_v = val_flat[valid]
    order = np.argsort(lab_v, kind="mergesort")
    sorted_labels = lab_v[order]
    vals_sorted = val_v[order]
    uniq, starts, counts = np.unique(sorted_labels, return_index=True, return_counts=True)
    return uniq.astype(np.int64), starts.astype(np.int64), counts.astype(np.int64), vals_sorted


def per_label_sum_mean(uniq, starts, counts, vals_sorted):
    if uniq.size == 0:
        return np.array([], dtype=float), np.array([], dtype=float)
    sums = np.add.reduceat(vals_sorted, starts)
    means = sums / counts
    return sums.astype(float), means.astype(float)


def per_label_median(uniq, starts, counts, vals_sorted):
    out = np.empty(uniq.size, dtype=float)
    for i in range(uniq.size):
        sl = slice(starts[i], starts[i] + counts[i])
        out[i] = float(np.median(vals_sorted[sl]))
    return out


def per_label_top_stats(uniq, starts, counts, vals_sorted, frac, fn):
    out = np.empty(uniq.size, dtype=float)
    for i in range(uniq.size):
        sl = slice(starts[i], starts[i] + counts[i])
        vals = np.array(vals_sorted[sl], copy=True)
        n = vals.size
        k = max(1, int(np.ceil(frac * n)))
        kth = n - k
        top = np.partition(vals, kth)[kth:] if kth > 0 else vals
        out[i] = float(np.mean(top) if fn == "mean" else np.median(top)) if top.size else np.nan
    return out


def calculate_bcv(cell_pixels, coords, centroid, n_sectors, top_frac=None):
    if cell_pixels.size == 0:
        return np.nan
    pixels = cell_pixels
    use_coords = coords
    if top_frac is not None and 0 < top_frac < 1:
        k = max(1, int(np.ceil(top_frac * pixels.size)))
        threshold = np.partition(pixels, pixels.size - k)[pixels.size - k]
        keep = pixels >= threshold
        pixels = pixels[keep]
        use_coords = coords[keep]
    if pixels.size == 0:
        return np.nan
    cy, cx = centroid
    angles = np.degrees(np.arctan2(use_coords[:, 0] - cy, use_coords[:, 1] - cx)) + 180
    sector_width = 360.0 / n_sectors
    sectors = np.floor(angles / sector_width).astype(int)
    sectors[sectors == n_sectors] = n_sectors - 1
    means = np.zeros(n_sectors, dtype=float)
    for i in range(n_sectors):
        mask = sectors == i
        if np.any(mask):
            means[i] = float(np.mean(pixels[mask]))
    mean_of_means = float(np.mean(means))
    return float(np.std(means) / mean_of_means) if mean_of_means else np.nan


def process_core(path, aggregation_specs, dye_channels, protein_channels, n_sectors, check_panel=False):
    empty = {name: [] for name in aggregation_specs}
    manifest = {"input_path": str(path), "status": "failed"}
    try:
        arr, meta, _ = OMETIFFReader(fpath=path).read()
        names = get_ordered_channel_names(meta)
        idx = {str(n).lower(): i for i, n in enumerate(names)}
        if len(idx)!=len(names):raise ValueError("Duplicate channel names")
        if check_panel and {n for n in names if n.casefold() not in TECHNICAL_CHANNEL_NAMES} != set(dye_channels):
            raise ValueError("Intensity panels differ between images. Process each panel separately.")
        if "cell_mask" not in idx:
            manifest.update({"status": "missing_cell_mask", "channels": len(names)})
            return empty, manifest
        cell_mask = np.squeeze(arr[idx["cell_mask"]]).astype(np.int64, copy=False)
        props = regionprops(cell_mask)
        if not props:
            manifest.update({"status": "no_cells", "channels": len(names)})
            return empty, manifest
        slide_id, core_id = core_ids_from_path(path)
        cell_ids = np.array([int(p.label) for p in props], dtype=np.int64)
        geom = {
            int(p.label): {
                "slide_id": slide_id,
                "core_id": core_id,
                "cell_id": int(p.label),
                "unique_cell_id": f"{slide_id}_{core_id}_{int(p.label)}",
                "cell_area": float(p.area),
                "cell_circumference": float(p.perimeter),
                "centroid_y": float(p.centroid[0]),
                "centroid_x": float(p.centroid[1]),
            }
            for p in props
        }
        output_markers = dye_channels + protein_channels
        base_rows = {cid: dict(geom[cid], **{m: np.nan for m in output_markers}) for cid in geom}
        per_agg = {name: [dict(base_rows[cid]) for cid in cell_ids] for name in aggregation_specs}
        cid_to_row = {int(cid): i for i, cid in enumerate(cell_ids)}
        uniq, starts, counts, _ = group_labels_and_values(cell_mask, cell_mask)
        if uniq.size == 0:
            manifest.update({"status": "no_labeled_pixels", "channels": len(names)})
            return empty, manifest

        def assign_channel(column_name, image):
            _, _, _, vals_sorted = group_labels_and_values(cell_mask, image)
            if vals_sorted.size == 0:
                return
            sums, means = per_label_sum_mean(uniq, starts, counts, vals_sorted)
            medians = per_label_median(uniq, starts, counts, vals_sorted)
            cache = {"sum": sums, "mean": means, "median": medians}
            for agg_name, spec in aggregation_specs.items():
                if agg_name not in cache:
                    cache[agg_name] = per_label_top_stats(uniq, starts, counts, vals_sorted, spec["top"], spec["fn"])
                vals = cache[agg_name]
                for i, lbl in enumerate(uniq):
                    row_i = cid_to_row.get(int(lbl))
                    if row_i is not None:
                        per_agg[agg_name][row_i][column_name] = float(vals[i])

        channel_images = {}
        for dye in dye_channels:
            key = dye.lower()
            if key in idx:
                channel_images[dye] = arr[idx[key]]
                assign_channel(dye, channel_images[dye])
        for protein in protein_channels:
            key = f"{protein}_bgsubv1".lower()
            if key in idx:
                channel_images[protein] = arr[idx[key]]
                assign_channel(protein, channel_images[protein])

        missing = sorted(set(output_markers) - set(channel_images))
        if missing:
            raise ValueError(f"Missing requested channels: {missing}")
        cell_info = {int(p.label): {"coords": p.coords, "centroid": p.centroid} for p in props}
        for cid, info in cell_info.items():
            row_i = cid_to_row.get(cid)
            if row_i is None:
                continue
            coords = info["coords"]
            for marker in output_markers:
                img = channel_images.get(marker)
                for agg_name, spec in aggregation_specs.items():
                    if img is None:
                        per_agg[agg_name][row_i][f"{marker}_BCV"] = np.nan
                    else:
                        pixels = img[coords[:, 0], coords[:, 1]]
                        per_agg[agg_name][row_i][f"{marker}_BCV"] = calculate_bcv(
                            pixels, coords, info["centroid"], n_sectors, spec.get("top")
                        )
        manifest.update(
            {
                "status": "ok",
                "channels": len(names),
                "cell_count": int(len(props)),
                "markers_present": ",".join(sorted(channel_images.keys())),
            }
        )
        return per_agg, manifest
    except Exception as exc:
        manifest["error"] = repr(exc)
        return empty, manifest


def write_rows(path, rows, header):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=header, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def write_qc_plots(output_root, rows, markers):
    if not rows:
        return
    qc = output_root / "qc"
    qc.mkdir(parents=True, exist_ok=True)

    areas = np.array([float(r.get("cell_area", np.nan)) for r in rows], dtype=float)
    fig, ax = plt.subplots(figsize=(5, 3.5), dpi=180)
    ax.hist(areas[np.isfinite(areas)], bins=80, color="0.25")
    ax.set_title("Cell area distribution")
    ax.set_xlabel("Cell area")
    ax.set_ylabel("Cells")
    fig.tight_layout()
    fig.savefig(qc / "cell_area_histogram.png")
    plt.close(fig)

    counts = {}
    for row in rows:
        key = f"{row.get('slide_id', '')}_{row.get('core_id', '')}"
        counts[key] = counts.get(key, 0) + 1
    fig, ax = plt.subplots(figsize=(max(5, len(counts) * 0.6), 3.5), dpi=180)
    labels = list(counts.keys())
    ax.bar(range(len(labels)), [counts[k] for k in labels], color="0.35")
    ax.set_xticks(range(len(labels)))
    ax.set_xticklabels(labels, rotation=45, ha="right")
    ax.set_ylabel("Cells")
    ax.set_title("Cell count by core")
    fig.tight_layout()
    fig.savefig(qc / "cell_count_by_core.png")
    plt.close(fig)

    p95 = []
    plotted_markers = []
    for marker in markers:
        vals = np.array([float(r.get(marker, np.nan)) for r in rows], dtype=float)
        vals = vals[np.isfinite(vals)]
        if vals.size:
            plotted_markers.append(marker)
            p95.append(float(np.nanpercentile(vals, 95)))
    if plotted_markers:
        fig, ax = plt.subplots(figsize=(max(7, len(plotted_markers) * 0.35), 3.8), dpi=180)
        ax.bar(range(len(plotted_markers)), p95, color="0.3")
        ax.set_xticks(range(len(plotted_markers)))
        ax.set_xticklabels(plotted_markers, rotation=60, ha="right")
        ax.set_ylabel("P95 intensity")
        ax.set_title("Marker intensity QC")
        fig.tight_layout()
        fig.savefig(qc / "marker_p95_intensity.png")
        plt.close(fig)


def main():
    args = parse_args()
    input_root = Path(args.input_dir).resolve()
    output_root = Path(args.output_dir).resolve()
    output_root.mkdir(parents=True, exist_ok=True)
    if args.dye_channels is None and args.protein_channels is None:
        try:
            dye_channels = discover_measurement_channels(input_root, args.file_pattern)
            protein_channels = []
        except ValueError as exc:
            write_rows(output_root / "step07_feature_manifest.csv",
                       [{"status": "failed", "error": str(exc)}], ["status", "error"])
            raise SystemExit(f"Incomplete feature extraction: {exc}") from exc
    else:
        dye_channels = split_csv(args.dye_channels or "")
        protein_channels = split_csv(args.protein_channels or "")
    columns = dye_channels + protein_channels
    header = ID_COLS + columns + [f"{m}_BCV" for m in columns]
    if len(set(header)) != len(header):
        raise ValueError("Intensity channel names collide with identifier or BCV columns")
    requested_aggs = split_csv(args.aggregations)
    aggregation_specs = {name: DEFAULT_AGG_SPECS[name] for name in requested_aggs if name in DEFAULT_AGG_SPECS}
    if not (dye_channels or protein_channels) or len(set(dye_channels + protein_channels)) != len(dye_channels + protein_channels) or args.n_sectors < 1:
        raise ValueError("Specify unique marker names and a positive sector count")
    if set(requested_aggs) != set(aggregation_specs):
        raise ValueError("Unknown aggregation name")
    if not aggregation_specs:
        raise ValueError("No valid aggregations requested.")
    # Slide and core IDs may legitimately contain QC, mask, overlay or boundary.
    # Require the cell_mask channel in every selected image instead of guessing by name.
    files = sorted(p for p in input_root.rglob(args.file_pattern)
                   if p.is_file() and p.suffix.lower() in {".tif",".tiff"})
    if not files: raise ValueError("No matching input TIFFs")
    if args.max_files is not None:
        if args.max_files < 1: raise ValueError("Use a positive file limit")
        files = files[: args.max_files]
    keys = [core_ids_from_path(f) for f in files]
    if len(set(keys)) != len(keys) or len({"_".join(k) for k in keys}) != len(keys):
        raise ValueError("Duplicate slide/core pair or ambiguous composite core ID")
    for name in aggregation_specs:
        if (output_root / f"{args.prefix}_{name}.csv").exists():
            raise FileExistsError("Choose a fresh feature output directory")
    n_workers = args.n_workers if args.n_workers > 0 else get_allocated_cpus()
    results = Parallel(n_jobs=n_workers)(
        delayed(process_core)(p, aggregation_specs, dye_channels, protein_channels, args.n_sectors,
                              args.dye_channels is None and args.protein_channels is None)
        for p in tqdm(files, desc="Step07 single-cell features")
    )
    output_markers = dye_channels + protein_channels
    header = ID_COLS + output_markers + [f"{m}_BCV" for m in output_markers]
    agg_to_rows = {name: [] for name in aggregation_specs}
    manifests = []
    for per_core, manifest in results:
        slide,core=core_ids_from_path(Path(manifest["input_path"]))
        manifest.update(slide_id=slide,core_id=core)
        manifests.append(manifest)
        for name in aggregation_specs:
            agg_to_rows[name].extend(per_core.get(name, []))
    qc_source_name = "top_50_mean" if "top_50_mean" in agg_to_rows else ("mean" if "mean" in agg_to_rows else next(iter(agg_to_rows)))
    write_rows(output_root / "step07_feature_manifest.csv", manifests, sorted({k for row in manifests for k in row}))
    summary = {
        "input_files": len(files),
        "ok": sum(1 for r in manifests if r.get("status") == "ok"),
        "failed": sum(1 for r in manifests if r.get("status") != "ok"),
        "aggregations": list(aggregation_specs.keys()),
        "cells_total": int(sum(int(r.get("cell_count", 0) or 0) for r in manifests)),
    }
    (output_root / "step07_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(summary)
    if summary["failed"] or not summary["cells_total"]:
        raise SystemExit("Incomplete feature extraction. Check step07_feature_manifest.csv.")
    for name, rows in agg_to_rows.items():
        if (len(rows)!=summary["cells_total"] or len({r["unique_cell_id"] for r in rows})!=len(rows)
            or {(r["slide_id"],r["core_id"]) for r in rows}!=set(keys)):
            raise ValueError("Incomplete feature cohort or duplicate composite IDs")
    for name, rows in agg_to_rows.items():
        write_rows(output_root / f"{args.prefix}_{name}.csv", rows, header)
    write_qc_plots(output_root, agg_to_rows[qc_source_name], output_markers)


if __name__ == "__main__":
    main()
