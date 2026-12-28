import argparse
import contextlib
import logging
import tempfile
import time

@contextlib.contextmanager
def single_gpu():
    """Serialize the example GPU jobs when two independent runs overlap."""
    path = Path(tempfile.gettempdir()) / "comet_protocol_cellsam.lock"
    with path.open("a+b") as lock:
        if os.name=="nt":
            import msvcrt
            lock.seek(0)
            while True:
                try:
                    msvcrt.locking(lock.fileno(),msvcrt.LK_NBLCK,1)
                    break
                except OSError as e:
                    if e.errno!=13: raise
                    time.sleep(2)
        else:
            import fcntl
            fcntl.flock(lock.fileno(),fcntl.LOCK_EX)
        yield

def checked_predict(fn,*args,**kw):
    """Adapt the no-proposal sentinel used by the pinned CellSAM v1.2 source.
    The upstream WSI helper catches *all* exceptions and paints black tiles.
    Propagate failures instead. All changes are local to this Python process.
    """
    import cellSAM.wsi as wsi
    original=wsi.segment_chunk
    manifest=[]
    def checked_chunk(chunk,model=None,**options):
        real_predict=model.predict
        class NoProposals(Exception):
            pass
        class BlankTile(Exception):
            pass
        def predict(*a,**k):
            # The upstream percentile transform returns (image, None) for
            # an all-zero tensor. Test the actual normalized model input.
            if a and not a[0].any():
                raise BlankTile
            result=real_predict(*a,**k)
            if result is None or (isinstance(result,tuple) and len(result)==4 and all(x is None for x in result)):
                raise NoProposals
            return result
        model.predict=predict
        try:
            if not np.any(chunk):
                raise BlankTile
            mask=wsi.segment_cellular_image(chunk,model,**options)[0]
            status="predicted"
        except BlankTile:
            mask=np.zeros(chunk.shape[:2],dtype=np.int32)
            status="blank"
        except NoProposals:
            mask=np.zeros(chunk.shape[:2],dtype=np.int32)
            status="no_proposals"
        finally:
            model.predict=real_predict
        if mask.shape!=chunk.shape[:2]:
            raise ValueError(f"Unexpected tile dimensions {mask.shape}")
        manifest.append(dict(tile_index=len(manifest),status=status,foreground_pixels=int(np.count_nonzero(mask)),
                             signal_pixels=int(np.count_nonzero(np.asarray(chunk).any(axis=-1)))))
        return mask.astype(np.int32),mask.max()
    with single_gpu():
        wsi.segment_chunk=checked_chunk
        try:
            result=fn(*args,**kw)
        finally:
            wsi.segment_chunk=original
    if kw.get("use_wsi") and not manifest:
        raise RuntimeError("Unexpected WSI path, check CellSAM commit")
    return result,manifest

import os
import re
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import imageio.v3 as iio
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import tifffile as tiff
from joblib import Parallel, delayed
from skimage.segmentation import find_boundaries


def parse_args():
    parser = argparse.ArgumentParser(
        description="Run CellSAM on tissue-segmented core TIFF files with mirrored output structure.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--input_dir", required=True, help="Root directory containing tissue-segmented core TIFF files.")
    parser.add_argument("--output_dir", required=True, help="Root directory for CellSAM mask outputs.")
    parser.add_argument("--qc_dir", default=None, help="Directory for run manifest and optional QC summaries.")
    parser.add_argument("--file_pattern", default="*.tif*", help="TIFF glob pattern to process.")
    parser.add_argument("--no_recursive", action="store_true", help="Only process TIFFs directly inside input_dir.")
    parser.add_argument("--max_files", type=int, default=None, help="Optional maximum number of files to process.")
    parser.add_argument("--mask_suffix", default="cellsam_mask.tiff", help="Suffix appended to input stem for output masks.")
    parser.add_argument("--num_cores", type=int, default=1, help="Number of files to process in parallel. Use 1 when running CellSAM on one GPU.")
    parser.add_argument("--nuclear_index", type=int, default=0, help="Nuclear channel index.")
    parser.add_argument(
        "--membrane_index",
        type=int,
        default=None,
        help="Membrane or support channel index. Alternatively supply its exact OME name.",
    )
    parser.add_argument("--nuclear_channel", default="", help="Optional nuclear channel name if channel metadata are present.")
    parser.add_argument("--membrane_channel", default="", help="Optional membrane channel name if channel metadata are present.")
    parser.add_argument(
        "--input_has_tissue_mask_channel",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="Input stack contains a final tissue-mask channel appended by Step 2.",
    )
    parser.add_argument("--tissue_mask_index", type=int, default=-1, help="Tissue-mask channel index when Step 2 appended the mask.")
    parser.add_argument("--use_tissue_mask_roi", action=argparse.BooleanOptionalAction, default=True, help="Restrict CellSAM input to the Step 2 tissue-mask bounding box and zero tissue-negative pixels.")
    parser.add_argument("--tissue_bbox_padding", type=int, default=64, help="Padding in pixels around the tissue-mask bounding box.")
    parser.add_argument("--min_tissue_pixels", type=int, default=100, help="Minimum tissue-positive pixels required to run CellSAM.")
    parser.add_argument("--cellsam_api", choices=["cellsam_pipeline", "segment_cellular_image"], default="cellsam_pipeline", help="CellSAM API to call. Default preserves the original pipeline.")
    parser.add_argument("--chunks", type=int, default=256, help="CellSAM pipeline chunk size.")
    parser.add_argument("--model_path", default=None, help="Validated CellSAM v1.2 checkpoint for either API. Defaults to cellsam_general.pt.")
    parser.add_argument("--low_contrast_enhancement", action="store_true", help="Enable CellSAM pipeline low-contrast enhancement.")
    parser.add_argument("--swap_channels", action="store_true", help="Swap channels during CellSAM pipeline processing.")
    parser.add_argument("--use_wsi", action=argparse.BooleanOptionalAction, default=True, help="Use CellSAM pipeline WSI mode.")
    parser.add_argument("--gauge_cell_size", action="store_true", help="Enable CellSAM pipeline cell-size gauging.")
    parser.add_argument("--block_size", type=int, default=400, help="CellSAM pipeline block size.")
    parser.add_argument("--overlap", type=int, default=56, help="CellSAM pipeline block overlap.")
    parser.add_argument("--iou_depth", type=int, default=56, help="CellSAM pipeline IoU depth.")
    parser.add_argument("--iou_threshold", type=float, default=0.5, help="CellSAM pipeline IoU threshold.")
    parser.add_argument("--device", default="cuda", help="Device passed to cellSAM.segment_cellular_image.")
    parser.add_argument("--bbox_threshold", type=float, default=0.2, help="CellSAM bounding-box threshold.")
    parser.add_argument("--normalize", action="store_true", help="Pass normalize=True to CellSAM.")
    parser.add_argument("--postprocess", action="store_true", help="Pass postprocess=True to CellSAM.")
    parser.add_argument("--remove_boundaries", action="store_true", help="Pass remove_boundaries=True to CellSAM.")
    parser.add_argument("--fast", action="store_true", help="Pass fast=True to CellSAM.")
    parser.add_argument("--dry_run", action="store_true", help="Validate discovery/channels/output paths without importing or running CellSAM.")
    return parser.parse_args()


def get_allocated_cpus():
    try:
        return len(os.sched_getaffinity(0))
    except AttributeError:
        for var in ["SLURM_CPUS_PER_TASK", "LSB_DJOB_NUMPROC", "NSLOTS"]:
            if var in os.environ:
                return int(os.environ[var])
        return os.cpu_count() or 1


def discover_tiffs(input_dir, file_pattern, recursive=True):
    input_path = Path(input_dir)
    pattern = "**/" + file_pattern if recursive else file_pattern
    files = sorted(input_path.glob(pattern))
    return [
        p for p in files
        if p.is_file()
        and p.suffix.lower() in {".tif", ".tiff"}
    ]


def read_channel_names(tif):
    names = []
    ome_metadata = tif.ome_metadata
    if not ome_metadata:
        return names
    try:
        root = ET.fromstring(ome_metadata)
        for channel in root.iter("{http://www.openmicroscopy.org/Schemas/OME/2016-06}Channel"):
            names.append(channel.attrib.get("Name", ""))
    except Exception:
        return []
    return names


def normalize_to_cyx(arr):
    if arr.ndim != 3:
        raise ValueError(f"Expected a 3D TIFF stack, got shape {arr.shape}")
    if arr.shape[-1] < arr.shape[0]:
        return np.transpose(arr, (2, 0, 1))
    return arr


def resolve_index(index, channel_count):
    resolved = index if index >= 0 else channel_count + index
    if resolved < 0 or resolved >= channel_count:
        raise ValueError(f"Channel index {index} resolves to {resolved}, outside 0-{channel_count - 1}")
    return resolved


def bbox_from_mask(mask, padding):
    yy, xx = np.where(mask)
    if yy.size == 0:
        return None
    y0 = max(0, int(yy.min()) - padding)
    y1 = min(mask.shape[0], int(yy.max()) + padding + 1)
    x0 = max(0, int(xx.min()) - padding)
    x1 = min(mask.shape[1], int(xx.max()) + padding + 1)
    return slice(y0, y1), slice(x0, x1)


def signal_indices(args, channel_names, channel_count):
    def choose(name, index):
        if name:
            if channel_names.count(name) != 1:
                raise ValueError(f"Expected one OME channel named {name!r}")
            return channel_names.index(name)
        if index is None:
            raise ValueError("Specify --membrane_index or --membrane_channel for your panel")
        return resolve_index(index, channel_count)
    return (choose(getattr(args, "nuclear_channel", ""), args.nuclear_index),
            choose(getattr(args, "membrane_channel", ""), args.membrane_index))


def inspect_tiff(path, args):
    with tiff.TiffFile(path) as tif:
        series = tif.series[0]
        shape = tuple(series.shape)
        axes = series.axes
        channel_names = read_channel_names(tif)

    if len(shape) != 3:
        raise ValueError(f"{path} is not a 3D stack: shape={shape}, axes={axes}")

    if axes not in ("CYX","YXC"):
        raise ValueError(f"Use explicit CYX or YXC axes, found {axes}")
    if "C" in axes:
        channel_count = shape[axes.index("C")]
    else:
        channel_count = shape[0] if shape[0] <= shape[-1] else shape[-1]

    nuclear_idx, membrane_idx = signal_indices(args, channel_names, channel_count)
    tissue_idx = resolve_index(args.tissue_mask_index, channel_count) if args.input_has_tissue_mask_channel else None

    if args.input_has_tissue_mask_channel and resolve_index(args.tissue_mask_index, channel_count) in (nuclear_idx, membrane_idx):
        raise ValueError(
            f"{path} nuclear or support index selects tissue channel {tissue_idx}, "
            "which is expected to be the appended tissue mask. Check both input indices or set "
            "--no-input_has_tissue_mask_channel if this input has no appended tissue mask."
        )

    return {
        "shape": shape,
        "axes": axes,
        "channel_count": channel_count,
        "nuclear_index_resolved": nuclear_idx,
        "membrane_index_resolved": membrane_idx,
        "tissue_mask_index_resolved": tissue_idx,
        "channel_names": "|".join(channel_names),
    }


def load_cellsam_input(path, args):
    with tiff.TiffFile(path) as tif:
        channel_names = read_channel_names(tif)
        arr = tif.series[0].asarray()
        if tif.series[0].axes=="YXC": arr=np.moveaxis(arr,-1,0)
        elif tif.series[0].axes!="CYX": raise ValueError("Expected CYX or YXC")
    channel_count = arr.shape[0]
    nuclear_idx, membrane_idx = signal_indices(args, channel_names, channel_count)
    if args.input_has_tissue_mask_channel and resolve_index(args.tissue_mask_index, channel_count) in (nuclear_idx, membrane_idx):
        raise ValueError("membrane_index resolved to appended tissue-mask channel")

    nuclear_img = arr[nuclear_idx, ...]
    membrane_img = arr[membrane_idx, ...]
    if args.input_has_tissue_mask_channel:
        tissue_idx = resolve_index(args.tissue_mask_index, channel_count)
        if not np.isin(arr[tissue_idx],[0,1]).all():
            raise ValueError("Require a binary 0/1 tissue mask")
        tissue_mask = np.squeeze(arr[tissue_idx, ...]) > 0
    else:
        tissue_mask = np.ones(nuclear_img.shape, dtype=bool)

    tissue_pixels = int(np.count_nonzero(tissue_mask))
    if tissue_pixels < args.min_tissue_pixels:
        raise ValueError(f"Tissue mask has too few positive pixels: {tissue_pixels}")

    if args.use_tissue_mask_roi:
        bbox = bbox_from_mask(tissue_mask, args.tissue_bbox_padding)
        if bbox is None:
            raise ValueError("No tissue-positive pixels found for ROI")
    else:
        bbox = (slice(0, tissue_mask.shape[0]), slice(0, tissue_mask.shape[1]))

    ys, xs = bbox
    tissue_crop = tissue_mask[ys, xs]
    nuclear_crop = np.array(nuclear_img[ys, xs], copy=True)
    membrane_crop = np.array(membrane_img[ys, xs], copy=True)
    nuclear_crop[~tissue_crop] = 0
    membrane_crop[~tissue_crop] = 0

    merged_img = np.zeros((nuclear_crop.shape[0], nuclear_crop.shape[1], 3), dtype=nuclear_crop.dtype)
    merged_img[:, :, 1] = nuclear_crop
    merged_img[:, :, 2] = membrane_crop
    return {
        "img": merged_img,
        "tissue_crop": tissue_crop,
        "bbox": bbox,
        "full_shape": tissue_mask.shape,
        "nuclear_full": nuclear_img,
        "tissue_pixels": tissue_pixels,
    }


def robust_display(img):
    p1, p99 = np.nanpercentile(img, [1, 99])
    if not np.isfinite(p1) or not np.isfinite(p99) or p1 >= p99:
        p1, p99 = float(np.nanmin(img)), float(np.nanmax(img))
    return np.clip((img - p1) / max(p99 - p1, 1e-6), 0, 1)


def save_segmentation_overlay(image, mask, out_png):
    out_png.parent.mkdir(parents=True, exist_ok=True)
    boundary = find_boundaries(mask, mode="outer")
    fig, ax = plt.subplots(figsize=(5, 5), dpi=180)
    ax.imshow(robust_display(image), cmap="gray")
    ax.imshow(np.ma.masked_where(~boundary, boundary), cmap="autumn", alpha=0.9)
    ax.axis("off")
    fig.savefig(out_png, bbox_inches="tight", pad_inches=0)
    plt.close(fig)


def build_task(path, input_root, output_root, args):
    rel_path = path.relative_to(input_root)
    output_dir = output_root / rel_path.parent
    output_path = output_dir / f"{path.stem}_{args.mask_suffix}"
    return {"input_path": path, "output_path": output_path, "relative_path": rel_path}


def run_task(task, args, qc_root):
    input_path = task["input_path"]
    output_path = task["output_path"]
    try:
        info = inspect_tiff(input_path, args)
        output_path.parent.mkdir(parents=True, exist_ok=True)

        if args.dry_run:
            return {
                "input_path": str(input_path),
                "output_path": str(output_path),
                "status": "dry_run_ok",
                **{k: v for k, v in info.items() if k != "shape"},
                "shape": "x".join(map(str, info["shape"])),
            }

        loaded = load_cellsam_input(input_path, args)
        from segmentation_methods import verified_cellsam, sha256
        import torch
        checkpoint = verified_cellsam(args.model_path)
        load = torch.load
        def load_checked(path, *values, **kwargs):
            if isinstance(path, (str, os.PathLike)) and Path(path).resolve() == checkpoint.resolve():
                kwargs.setdefault("weights_only", False)
            return load(path, *values, **kwargs)
        torch.load = load_checked
        try:
            if args.cellsam_api == "cellsam_pipeline":
                from cellSAM import cellsam_pipeline

                mask_crop,tiles = checked_predict(cellsam_pipeline,
                    loaded["img"],
                    chunks=args.chunks,
                    model_path=str(checkpoint),
                    bbox_threshold=args.bbox_threshold,
                    low_contrast_enhancement=args.low_contrast_enhancement,
                    swap_channels=args.swap_channels,
                    use_wsi=args.use_wsi,
                    gauge_cell_size=args.gauge_cell_size,
                    block_size=args.block_size,
                    overlap=args.overlap,
                    iou_depth=args.iou_depth,
                    iou_threshold=args.iou_threshold,
                )
            else:
                from cellSAM import segment_cellular_image
                from cellSAM.model import get_local_model

                result = segment_cellular_image(
                    loaded["img"],
                    model=get_local_model(str(checkpoint)),
                    normalize=args.normalize,
                    postprocess=args.postprocess,
                    remove_boundaries=args.remove_boundaries,
                    bbox_threshold=args.bbox_threshold,
                    fast=args.fast,
                    device=args.device,
                )
                mask_crop = result[0] if isinstance(result, tuple) else result
        finally:
            torch.load = load
        if args.cellsam_api=="cellsam_pipeline" and tiles:
            log=qc_root/"tiles"/task["relative_path"].with_suffix(".csv")
            log.parent.mkdir(parents=True,exist_ok=True)
            pd.DataFrame(tiles).to_csv(log,index=False)
        mask_crop = np.squeeze(mask_crop)
        if mask_crop.ndim != 2:
            raise ValueError(f"CellSAM returned non-2D mask: {mask_crop.shape}")
        if (mask_crop.shape != loaded["tissue_crop"].shape or not np.isfinite(mask_crop).all()
                or mask_crop.min() < 0 or mask_crop.max() > np.iinfo(np.uint32).max
                or not np.equal(mask_crop, np.floor(mask_crop)).all()):
            raise ValueError("CellSAM produced invalid label values or shape")
        mask_crop = mask_crop.astype(np.uint32, copy=False)
        mask_crop[~loaded["tissue_crop"]] = 0
        mask = np.zeros(loaded["full_shape"], dtype=np.uint32)
        ys, xs = loaded["bbox"]
        mask[ys, xs] = mask_crop
        iio.imwrite(output_path, mask)
        label_count = int(np.count_nonzero(np.unique(mask)))
        rel_png = task["relative_path"].with_suffix(".png")
        save_segmentation_overlay(loaded["nuclear_full"], mask, qc_root / "overlays" / rel_png)
        return {
            "input_path": str(input_path),
            "output_path": str(output_path),
            "status": "cellsam_ok",
            "mask_shape": "x".join(map(str, mask.shape)),
            "cell_count": label_count,
            "tissue_pixels": loaded["tissue_pixels"],
            "roi_shape": f"{loaded['img'].shape[0]}x{loaded['img'].shape[1]}",
            "cellsam_api": args.cellsam_api,
            "checkpoint": checkpoint.name,
            "checkpoint_sha256": sha256(checkpoint),
            "device": args.device,
            **{k: v for k, v in info.items() if k != "shape"},
            "shape": "x".join(map(str, info["shape"])),
        }
    except Exception as exc:
        return {
            "input_path": str(input_path),
            "output_path": str(output_path),
            "status": "failed",
            "error": repr(exc),
        }


def main():
    args = parse_args()
    input_root = Path(args.input_dir).resolve()
    output_root = Path(args.output_dir).resolve()
    qc_root = Path(args.qc_dir).resolve() if args.qc_dir else output_root / "qc"
    output_root.mkdir(parents=True, exist_ok=True)
    qc_root.mkdir(parents=True, exist_ok=True)

    if not input_root.exists():
        print(f"Error: input_dir does not exist: {input_root}")
        sys.exit(1)

    files = discover_tiffs(input_root, args.file_pattern, recursive=not args.no_recursive)
    if args.max_files is not None:
        files = files[: args.max_files]
    print(f"Found {len(files)} TIFF files for Step 3 CellSAM segmentation.")

    if not files: raise ValueError("No input TIFFs")
    tasks = [build_task(path, input_root, output_root, args) for path in files]
    available_cpus = get_allocated_cpus()
    n_jobs = args.num_cores if 0 < args.num_cores <= available_cpus else available_cpus
    print(f"Using {n_jobs} workers out of {available_cpus} available CPUs.")
    print(f"Dry run: {args.dry_run}")
    print(f"Nuclear index: {args.nuclear_index}; membrane index: {args.membrane_index}")

    results = Parallel(n_jobs=n_jobs, verbose=10)(
        delayed(run_task)(task, args, qc_root) for task in tasks
    )

    manifest_path = qc_root / "cellsam_run_manifest.csv"
    pd.DataFrame(results).to_csv(manifest_path, index=False)
    print(f"Saved manifest: {manifest_path}")

    failures = [r for r in results if r.get("status") == "failed"]
    print(f"Completed tasks: {len(results) - len(failures)}")
    print(f"Failed tasks: {len(failures)}")
    if failures:
        sys.exit(1)


if __name__ == "__main__":
    main()
