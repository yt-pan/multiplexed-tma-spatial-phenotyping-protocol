"""Reusable method registry, provenance and evaluation helpers for Steps 3 and 4."""

from __future__ import annotations

import csv
import hashlib
import importlib.util
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Iterable

import numpy as np
import tifffile


ROOT = Path(__file__).resolve().parents[3]
REGISTRY_PATH = ROOT / "docs" / "segmentation_methods.json"
DEFAULT_METHODS = ("cellsam", "cellpose_sam", "cellpose", "stardist", "mediar", "instanseg", "watershed")


def load_registry() -> dict:
    return json.loads(REGISTRY_PATH.read_text(encoding="utf-8"))


def resolve_methods(value: str | Iterable[str]) -> list[str]:
    values = [value] if isinstance(value, str) else list(value)
    tokens = []
    for value in values:
        tokens.extend(x.strip().casefold() for x in value.split(",") if x.strip())
    aliases = {"cpsam": "cellpose_sam", "instansag": "instanseg"}
    if len(tokens) == 1 and tokens[0] in {"all", "*"}:
        return list(DEFAULT_METHODS)
    output = []
    registry = load_registry()["methods"]
    for token in tokens:
        method = aliases.get(token, token)
        if method not in registry:
            raise ValueError(f"Unknown segmentation method {token}. Choose from {', '.join(DEFAULT_METHODS)}")
        if method not in output:
            output.append(method)
    if not output:
        raise ValueError("At least one segmentation method is required")
    return output


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def file_sha256_or_none(path: str | Path | None) -> str | None:
    if not path:
        return None
    p = Path(path)
    return sha256(p) if p.is_file() else None


def python_for(method: str, overrides: dict[str, str] | None = None) -> str:
    if overrides and method in overrides:
        return str(Path(overrides[method]).resolve())
    env_name = f"COMET_{method.upper()}_PYTHON_BIN"
    return os.environ.get(env_name, sys.executable)


def load_image(path: Path, nuclear_index: int = 0, support_index: int = 1) -> tuple[np.ndarray, np.ndarray, np.ndarray | None]:
    with tifffile.TiffFile(path) as tif:
        series = tif.series[0]
        arr = np.asarray(series.asarray())
        series_axes = series.axes
    if arr.ndim == 2:
        channels = arr[None, ...]
    elif arr.ndim == 3:
        if series_axes == "YXC":
            channels = np.moveaxis(arr, -1, 0)
        elif series_axes == "CYX":
            channels = arr
        elif arr.shape[-1] <= 32 and arr.shape[0] > 256:
            channels = np.moveaxis(arr, -1, 0)
        elif arr.shape[0] <= 32:
            channels = arr
        else:
            raise ValueError(f"Cannot infer channel axis for {path}, TIFF axes={series_axes}, shape={arr.shape}")
    else:
        raise ValueError(f"Expected a 2-D or channel-first 3-D TIFF, found {arr.shape} in {path}")
    if not 0 <= nuclear_index < len(channels) or not 0 <= support_index < len(channels):
        raise ValueError(f"Channel indices {nuclear_index},{support_index} are invalid for {path} with {len(channels)} channels")
    nuclear = np.asarray(channels[nuclear_index])
    support = np.asarray(channels[support_index])
    return nuclear, support, channels


def validate_mask(mask: np.ndarray, shape: tuple[int, int]) -> np.ndarray:
    mask = np.squeeze(np.asarray(mask))
    if mask.shape != shape or mask.ndim != 2:
        raise ValueError(f"Segmentation output has shape {mask.shape}, expected {shape}")
    if not np.isfinite(mask).all() or (mask < 0).any() or not np.equal(mask, np.floor(mask)).all():
        raise ValueError("Segmentation output must be finite, nonnegative integer labels")
    if np.max(mask,initial=0) > np.iinfo(np.uint32).max:
        raise ValueError("Mask IDs exceed the supported uint32 range")
    return mask.astype(np.uint32, copy=False)


def mask_stats(mask: np.ndarray) -> dict:
    positive = mask > 0
    ids, counts = np.unique(mask[positive], return_counts=True)
    return {
        "cell_count": int(len(ids)),
        "foreground_pixels": int(positive.sum()),
        "coverage_fraction": float(positive.mean()),
        "area_median": float(np.median(counts)) if len(counts) else None,
        "area_p05": float(np.percentile(counts, 5)) if len(counts) else None,
        "area_p95": float(np.percentile(counts, 95)) if len(counts) else None,
    }


def instance_metrics(reference: np.ndarray, prediction: np.ndarray, iou_threshold: float = 0.5) -> dict:
    if reference.shape != prediction.shape:
        raise ValueError(f"Ground truth shape {reference.shape} differs from prediction {prediction.shape}")
    ref_ids = np.unique(reference[reference > 0])
    pred_ids = np.unique(prediction[prediction > 0])
    ref_map = {int(x): i for i, x in enumerate(ref_ids)}
    pred_map = {int(x): i for i, x in enumerate(pred_ids)}
    overlap = {}
    for r, p in zip(reference.ravel(), prediction.ravel()):
        if r > 0 and p > 0:
            overlap[(ref_map[int(r)], pred_map[int(p)])] = overlap.get((ref_map[int(r)], pred_map[int(p)]), 0) + 1
    ref_area = np.bincount([ref_map[int(x)] for x in reference.ravel() if x > 0], minlength=len(ref_ids))
    pred_area = np.bincount([pred_map[int(x)] for x in prediction.ravel() if x > 0], minlength=len(pred_ids))
    candidates = []
    for (r, p), inter in overlap.items():
        union = int(ref_area[r] + pred_area[p] - inter)
        iou = inter / union if union else 0.0
        if iou > iou_threshold:
            candidates.append((iou, r, p, inter, union))
    candidates.sort(reverse=True)
    matched_r, matched_p = set(), set()
    ious = []
    for iou, r, p, _inter, _union in candidates:
        if r not in matched_r and p not in matched_p:
            matched_r.add(r); matched_p.add(p); ious.append(iou)
    tp = len(ious)
    nref, npred = len(ref_ids), len(pred_ids)
    ref_binary, pred_binary = reference > 0, prediction > 0
    inter = int(np.count_nonzero(ref_binary & pred_binary))
    union = int(np.count_nonzero(ref_binary | pred_binary))
    split_links = {}
    merge_links = {}
    for (r, p), value in overlap.items():
        if value * 10 >= ref_area[r]:
            split_links[r] = split_links.get(r, 0) + 1
        if value * 10 >= pred_area[p]:
            merge_links[p] = merge_links.get(p, 0) + 1
    split_ref = sum(value >= 2 for value in split_links.values())
    merged_pred = sum(value >= 2 for value in merge_links.values())
    iou_sum = float(sum(ious))
    foreground_iou = inter / union if union else None
    return {
        "nref": nref, "npred": npred, "tp": tp, "fp": npred - tp, "fn": nref - tp,
        "precision": tp / npred if npred else None,
        "recall": tp / nref if nref else None,
        "f1": 2 * tp / (npred + nref) if npred + nref else None,
        "pq": 2 * iou_sum / (npred + nref) if npred + nref else None,
        "dice": 2 * inter / (int(ref_binary.sum()) + int(pred_binary.sum())) if ref_binary.sum() + pred_binary.sum() else None,
        "iou": foreground_iou,
        "foreground_iou": foreground_iou,
        "matched_iou_mean": float(np.mean(ious)) if ious else None,
        "mean_iou": float(np.mean(ious)) if ious else None,
        "iou_sum": iou_sum,
        "intersection": inter,
        "area_sum": int(ref_binary.sum()) + int(pred_binary.sum()),
        "split_ref": split_ref,
        "merged_pred": merged_pred,
        "iou_threshold": iou_threshold,
    }


def write_csv(path: Path, rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = sorted({key for row in rows for key in row})
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader(); writer.writerows(rows)


def copy_mask(source: Path, destination: Path) -> None:
    destination.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(source, destination)


def command_backend(command: str, input_path: Path, output_path: Path, method: str, nucleus_output: Path | None = None) -> None:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    if nucleus_output is not None:
        nucleus_output.parent.mkdir(parents=True, exist_ok=True)
    rendered = command.format(input=str(input_path), output=str(output_path), nucleus_output=str(nucleus_output or ""), method=method)
    result = subprocess.run(rendered, shell=True, capture_output=True, text=True)
    if result.returncode:
        raise RuntimeError(f"{method} command failed with exit {result.returncode}: {result.stderr[-1000:]}")
    if not output_path.exists():
        raise RuntimeError(f"{method} command completed without creating {output_path}")



def verified_cellsam(checkpoint=None):
    """Return a checked v1.2 file for the built-in CellSAM backend."""
    path = Path(checkpoint or "~/.deepcell/models/cellsam_v1.2/cellsam_general.pt").expanduser()
    if not path.is_file():
        raise FileNotFoundError(f"Supply the CellSAM v1.2 checkpoint at {path} or use --checkpoint")
    if sha256(path) not in load_registry()["methods"]["cellsam"]["checkpoint_options"].values():
        raise ValueError("Unrecognized CellSAM v1.2 checkpoint. Check docs/segmentation_methods.json")
    return path
