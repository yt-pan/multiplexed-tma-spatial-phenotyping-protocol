"""Optional Step 3 benchmark and Step 4 final cell segmentation planner.

Step 3 can process a deterministic subset or every input with any selected methods.
Step 4 can reuse complete Step 3 masks and only compute the missing remainder.
"""

from __future__ import annotations

import argparse
import json
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import tifffile

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from segmentation_methods import (  # noqa: E402
    DEFAULT_METHODS, command_backend, copy_mask, file_sha256_or_none, instance_metrics,
    load_image, load_registry, mask_stats, python_for, resolve_methods, sha256, write_csv,
)


def parse_key_values(values: list[str] | None) -> dict[str, str]:
    result = {}
    for value in values or []:
        if "=" not in value:
            raise ValueError(f"Expected method=value, found {value}")
        key, val = value.split("=", 1)
        result[key.casefold()] = val
    return result


CUSTOM_METHOD_ID = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]*$")


def resolve_requested_methods(value: str, registry: dict, external_names: set[str]) -> list[str]:
    """Resolve built-in IDs and user-defined IDs backed by external results."""
    if value.strip().casefold() == "all":
        return list(DEFAULT_METHODS)
    result = []
    for token in value.split(","):
        token = token.strip()
        if not token:
            continue
        try:
            resolved = resolve_methods(token)
        except ValueError:
            key = token.casefold()
            if key not in external_names or not CUSTOM_METHOD_ID.fullmatch(key):
                raise ValueError(
                    f"Unknown segmentation method {token}. Use a registered method or provide "
                    f"--precomputed {token}=DIR or --method-command {token}=COMMAND with a safe method ID."
                )
            resolved = [key]
        for method in resolved:
            if method not in result:
                result.append(method)
    if not result:
        raise ValueError("At least one segmentation method is required")
    return result


def discover(root: Path, pattern: str) -> list[Path]:
    files = []
    for path in sorted(root.rglob(pattern)):
        if not path.is_file() or path.suffix.lower() not in {".tif", ".tiff"}:
            continue
        files.append(path)
    if not files:
        raise ValueError(f"No input TIFF files found under {root} with {pattern}")
    return files


def choose(files: list[Path], sample_size: int | None, sample_fraction: float | None, seed: int) -> tuple[list[Path], str]:
    if sample_size is None and sample_fraction is None:
        return files, "full"
    if sample_size is not None and sample_fraction is not None:
        raise ValueError("Choose --sample-size or --sample-fraction, not both")
    n = sample_size if sample_size is not None else max(1, int(round(len(files) * sample_fraction)))
    if n < 1 or n > len(files):
        raise ValueError(f"Sample size {n} is outside 1..{len(files)}")
    rng = np.random.default_rng(seed)
    selected = sorted(rng.choice(files, size=n, replace=False).tolist())
    return selected, "partial" if n < len(files) else "full"


def find_matching(root: Path | None, source: Path, input_root: Path) -> Path | None:
    if root is None:
        return None
    rel = source.relative_to(input_root)
    folder = root / rel.parent
    candidates = {folder / (source.stem + suffix + ext)
                  for suffix in ("", "_GTLabelImage", "_gt", "_mask", "_cell_mask", "_labels")
                  for ext in (".tif", ".tiff")}
    candidates.add(root / rel)
    found = {p for p in candidates if p.is_file()}
    if len(found) > 1:
        raise ValueError(f"Ambiguous reference labels for {rel}")
    return next(iter(found), None)


def find_matching_nucleus(root: Path | None, source: Path, input_root: Path) -> Path | None:
    if root is None:
        return None
    rel = source.relative_to(input_root)
    folder = root / rel.parent
    found = [p for p in folder.glob("*.tif*") if p.is_file()
             and p.stem.startswith(source.stem + "_")
             and p.stem.endswith(("_nucleus_mask", "_nuclei", "_nucleus"))]
    if len(found) > 1:
        raise ValueError(f"Ambiguous nuclear labels for {rel}")
    return next(iter(found), None)


def method_output(root: Path, method: str, source: Path, input_root: Path, suffix: str = "_mask.tiff") -> Path:
    rel = source.relative_to(input_root)
    return root / method / rel.parent / f"{source.stem}_{method}{suffix}"


def nucleus_output(cell_output: Path) -> Path:
    if cell_output.stem.endswith("_cell_mask"):
        stem = cell_output.stem[:-len("_cell_mask")] + "_nucleus_mask"
    elif cell_output.stem.endswith("_mask"):
        stem = cell_output.stem[:-len("_mask")] + "_nucleus_mask"
    else:
        stem = cell_output.stem + "_nucleus_mask"
    return cell_output.with_name(stem + cell_output.suffix)


def load_existing_manifest(path: Path) -> dict[tuple[str, str], dict]:
    if not path.exists():
        return {}
    import csv
    with path.open(encoding="utf-8", newline="") as handle:
        return {(row.get("method", ""), row.get("relative_path", "")): row for row in csv.DictReader(handle)}


def choose_best_method(reuse_from: Path | None) -> str:
    """Choose the method with the highest mean reference F1 from a benchmark."""
    if reuse_from is None:
        raise ValueError("--final-method auto requires --reuse-from pointing to a completed benchmark")
    metrics_path = reuse_from / "metrics.csv"
    if not metrics_path.exists():
        raise ValueError(f"Automatic method selection requires {metrics_path}")
    import csv
    import math
    manifest = load_existing_manifest(reuse_from / "segmentation_manifest.csv")
    required = {key[1] for key in manifest}
    values = {}
    with metrics_path.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle):
            if row.get("metric_source") != "ground_truth" or row.get("metric_status") != "ok":
                continue
            key = row["method"], row["relative_path"]
            if manifest.get(key, {}).get("status") != "ok":
                continue
            score = float(row["f1"])
            if not math.isfinite(score) or not 0 <= score <= 1:
                raise ValueError("Invalid instance F1")
            scores = values.setdefault(key[0], {})
            if key[1] in scores:
                raise ValueError("Duplicate field score: " + key[1])
            scores[key[1]] = score
    complete = {m: sum(v.values()) / len(v) for m, v in values.items() if set(v) == required}
    if not complete:
        raise ValueError("No method has reference F1 on every selected field. Select a method manually or complete Step 3.")
    return min(complete, key=lambda m: (-complete[m], m))


def subprocess_environment(python: str) -> dict[str, str]:
    """Make pip-installed CUDA libraries visible to a method subprocess."""
    env = os.environ.copy()
    executable = Path(python).resolve()
    site_packages = executable.parent.parent / "lib" / "python3.10" / "site-packages"
    library_paths = [str(path) for path in sorted((site_packages / "nvidia").glob("*/lib")) if path.is_dir()]
    if library_paths:
        old = env.get("LD_LIBRARY_PATH", "")
        env["LD_LIBRARY_PATH"] = ":".join(library_paths + ([old] if old else []))
    return env


def run_builtin(method: str, source: Path, target: Path, nucleus_target: Path | None, args, method_python: dict[str, str], method_checkpoints: dict[str, str], registry: dict) -> dict:
    python = python_for(method, method_python)
    worker = HERE / "segmentation_method_worker.py"
    model_name = args.model_name
    if method == "stardist":
        model_name = args.stardist_model_name
    elif method == "cellpose":
        model_name = args.cellpose_model_name
    elif method == "instanseg":
        model_name = args.instanseg_model_name
    checkpoint = method_checkpoints.get(method)
    if method == "cellsam" and not checkpoint:
        checkpoint = args.checkpoint
    command = [python, str(worker), "--method", method, "--input", str(source), "--output", str(target),
               "--nuclear-index", str(args.nuclear_index), "--support-index", str(args.support_index),
               "--device", args.device, "--model-name", model_name]
    if args.pixel_size is not None:
        command.extend(["--pixel-size", str(args.pixel_size)])
    if nucleus_target is not None and registry[method].get("provides_nucleus_mask", False):
        command.extend(["--nucleus-output", str(nucleus_target)])
    if checkpoint:
        command.extend(["--checkpoint", checkpoint])
    if args.mediar_root:
        command.extend(["--mediar-root", str(args.mediar_root)])
    if args.input_has_tissue_mask:
        command.extend(["--input-has-tissue-mask", "--tissue-mask-index", str(args.tissue_mask_index),
                        "--tissue-bbox-padding", str(args.tissue_bbox_padding), "--min-tissue-pixels", str(args.min_tissue_pixels)])
    started = time.perf_counter()
    result = subprocess.run(command, capture_output=True, text=True, env=subprocess_environment(python))
    if result.returncode:
        raise RuntimeError(f"{method} failed for {source.name} using {python}: {result.stderr[-2000:]}")
    if not target.exists():
        raise RuntimeError(f"{method} returned successfully without creating {target}")
    info = {"seconds": round(time.perf_counter() - started, 3), "python": python, "stdout_tail": result.stdout[-500:]}
    if nucleus_target is not None and nucleus_target.exists():
        info["nucleus_mask_path"] = str(nucleus_target)
    return info


def run_one(method: str, source: Path, target: Path, nucleus_target: Path, args, method_python: dict[str, str], method_checkpoints: dict[str, str], method_commands: dict[str, str], precomputed: dict[str, str], precomputed_nucleus: dict[str, str], registry: dict) -> dict:
    target.parent.mkdir(parents=True, exist_ok=True)
    if method in precomputed:
        source_mask = Path(precomputed[method]) / source.relative_to(args.input_dir)
        if not source_mask.exists():
            matches = list((Path(precomputed[method]) / source.relative_to(args.input_dir).parent).glob("*.tif*"))
            matches = [f for f in matches if f.is_file() and not f.stem.endswith(("_nucleus_mask", "_nuclei"))
                       and (f.stem == source.stem or f.stem.startswith(source.stem + "_"))]
            if len(matches) != 1:
                raise ValueError(f"Expected one precomputed {method} mask for {source}, found {len(matches)}")
            source_mask = matches[0]
        copy_mask(source_mask, target)
        info = {"backend_status": "precomputed", "source_mask": str(source_mask)}
        if method in precomputed_nucleus:
            nucleus = find_matching_nucleus(Path(precomputed_nucleus[method]), source, args.input_dir)
            if nucleus is None:
                raise FileNotFoundError(f"No precomputed nuclear mask for {method} and {source}")
            copy_mask(nucleus, nucleus_target)
            info["nucleus_mask_path"] = str(nucleus_target)
        return info
    if method in method_commands:
        command_backend(method_commands[method], source, target, method, nucleus_target)
        info = {"backend_status": "external_command"}
        if nucleus_target.exists():
            info["nucleus_mask_path"] = str(nucleus_target)
        return info
    if registry[method]["backend"] == "command":
        raise RuntimeError(f"{method} requires --method-command {method}=... or --precomputed {method}=...")
    return {"backend_status": "built_in", **run_builtin(method, source, target, nucleus_target if registry[method].get("provides_nucleus_mask", False) else None, args, method_python, method_checkpoints, registry)}


def run_cse(source: Path, mask: Path, nucleus: Path | None, args, output: Path) -> dict:
    if not args.evaluator_python:
        raise RuntimeError("Reference-free metrics require --evaluator-python pointing to CellSegmentationEvaluator")
    if nucleus is None:
        raise RuntimeError("CellSegmentationEvaluator requires a paired nuclear label image. Supply --nucleus-mask-dir or use a method that writes one.")
    worker = HERE / "cellsegmentationevaluator_worker.py"
    command = [args.evaluator_python, str(worker), "--image", str(source), "--cell-mask", str(mask), "--output", str(output),
               "--pixel-size", str(args.pixel_size)]
    command.extend(["--nucleus-mask", str(nucleus)])
    if args.input_has_tissue_mask:
        command.extend(["--exclude-channel", str(args.tissue_mask_index)])
    result = subprocess.run(command, capture_output=True, text=True, env=subprocess_environment(args.evaluator_python))
    if result.returncode:
        raise RuntimeError(f"CellSegmentationEvaluator failed for {source.name}: {result.stderr[-2000:]}")
    return json.loads(output.read_text(encoding="utf-8"))


def load_gt(path: Path) -> np.ndarray:
    arr = np.squeeze(tifffile.imread(path))
    if arr.ndim != 2 or arr.dtype.kind not in "iu":
        raise ValueError(f"Ground truth must be a 2-D integer label image: {path}")
    return arr


def flatten_metrics(value: dict, prefix: str = "") -> dict:
    flat = {}
    for key, item in value.items():
        name = f"{prefix}.{key}" if prefix else str(key)
        if isinstance(item, dict):
            flat.update(flatten_metrics(item, name))
        elif isinstance(item, (str, int, float, bool)) or item is None:
            flat[name] = item
    return flat


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument("--mode", choices=["benchmark", "final"], default="benchmark")
    p.add_argument("--input-dir", type=Path, required=True)
    p.add_argument("--output-dir", type=Path, required=True)
    p.add_argument("--methods", default="all", help="Comma-separated method IDs or all")
    p.add_argument("--final-method", help="One method used for final Step 4 masks")
    p.add_argument("--reuse-from", type=Path, help="Step 3 output to reuse in final mode")
    p.add_argument("--ground-truth-dir", type=Path)
    p.add_argument("--metrics", choices=["auto", "ground_truth", "cse", "internal", "both", "none"], default="auto")
    p.add_argument("--evaluator-python", help="Python interpreter containing CellSegmentationEvaluator")
    p.add_argument("--nucleus-mask-dir", type=Path, help="Directory containing matching nuclear label masks")
    p.add_argument("--precomputed-nucleus", action="append", help="method=directory of matching precomputed nuclear label masks")
    p.add_argument("--sample-size", type=int)
    p.add_argument("--sample-fraction", type=float)
    p.add_argument("--seed", type=int, default=17)
    p.add_argument("--file-pattern", default="*.tif*")
    p.add_argument("--nuclear-index", type=int, default=0)
    p.add_argument("--support-index", type=int, default=1)
    p.add_argument("--device", default="cpu")
    p.add_argument("--pixel-size", type=float, help="Acquisition spacing in micrometres per pixel")
    p.add_argument("--model-name", default="2D_versatile_fluo")
    p.add_argument("--stardist-model-name", default="2D_versatile_fluo")
    p.add_argument("--cellpose-model-name", default="cyto3")
    p.add_argument("--instanseg-model-name", default="fluorescence_nuclei_and_cells")
    p.add_argument("--checkpoint")
    p.add_argument("--mediar-root", type=Path)
    p.add_argument("--input-has-tissue-mask", action="store_true")
    p.add_argument("--tissue-mask-index", type=int, default=-1)
    p.add_argument("--tissue-bbox-padding", type=int, default=64)
    p.add_argument("--min-tissue-pixels", type=int, default=100)
    p.add_argument("--method-python", action="append")
    p.add_argument("--method-checkpoint", action="append")
    p.add_argument("--method-command", action="append")
    p.add_argument("--precomputed", action="append", help="method=directory of already generated masks")
    p.add_argument("--overwrite", action="store_true")
    p.add_argument("--continue-on-error", action="store_true", help="Record unavailable methods and continue the screen")
    args = p.parse_args()
    args.input_dir = args.input_dir.resolve(); args.output_dir = args.output_dir.resolve()
    if not args.input_dir.is_dir():
        raise ValueError(f"Input directory does not exist: {args.input_dir}")
    if args.output_dir.exists() and any(args.output_dir.iterdir()) and not args.overwrite:
        raise ValueError(f"Output directory is nonempty. Use a new directory or pass --overwrite: {args.output_dir}")
    registry = load_registry()["methods"]
    selected_final_method = choose_best_method(args.reuse_from) if args.mode == "final" and args.final_method == "auto" else args.final_method
    if args.mode != "final" and args.reuse_from:
        raise ValueError("--reuse-from is a Step 4 option")
    if args.metrics in {"ground_truth", "both"} and not args.ground_truth_dir:
        raise ValueError("--metrics ground_truth requires --ground-truth-dir")
    if args.metrics in {"cse", "both"} and not args.evaluator_python:
        raise ValueError(f"--metrics {args.metrics} requires --evaluator-python")
    method_python = parse_key_values(args.method_python)
    method_checkpoints = parse_key_values(args.method_checkpoint)
    method_commands = parse_key_values(args.method_command)
    precomputed = parse_key_values(args.precomputed)
    precomputed_nucleus = parse_key_values(args.precomputed_nucleus)
    external_names = set(precomputed) | set(method_commands)
    if args.mode == "final" and args.reuse_from:
        previous_provenance = json.loads((args.reuse_from / "segmentation_provenance.json").read_text())
        external_names.update(set(previous_provenance["methods"]) - set(registry))
    invalid_external = [name for name in external_names if not CUSTOM_METHOD_ID.fullmatch(name)]
    if invalid_external:
        raise ValueError(f"External method IDs must match {CUSTOM_METHOD_ID.pattern}: {invalid_external}")
    runtime_registry = dict(registry)
    methods = resolve_requested_methods(
        selected_final_method if args.mode == "final" and selected_final_method else args.methods,
        registry,
        external_names,
    )
    needs_spacing = ("instanseg" in methods and "instanseg" not in external_names) or (
        args.metrics in {"cse", "both"} or (args.metrics == "auto" and args.evaluator_python))
    if (args.pixel_size is None and needs_spacing) or (
            args.pixel_size is not None and not 0 < args.pixel_size < float("inf")):
        p.error("Provide a positive --pixel-size in micrometres per pixel for InstanSeg or CellSegmentationEvaluator")
    for method in methods:
        if method not in runtime_registry:
            runtime_registry[method] = {
                "display_name": method,
                "backend": "precomputed" if method in precomputed else "external_command",
                "environment": "user-provided",
                "package": "user-provided",
                "version": "user-provided",
                "checkpoint": "user-provided",
                "provides_nucleus_mask": method in precomputed_nucleus,
            }
    if "cellsam" in methods and "cellsam" not in external_names:
        if "cellsam" not in method_checkpoints and not args.checkpoint:
            args.checkpoint = str(Path.home()/".deepcell/models/cellsam_v1.2/cellsam_general.pt")
    if args.mode == "final" and len(methods) != 1:
        raise ValueError("Final mode requires exactly one --final-method")
    source_files = discover(args.input_dir, args.file_pattern)
    stems = [path.relative_to(args.input_dir).with_suffix("") for path in source_files]
    if len(set(stems)) != len(stems):
        raise ValueError("Use distinct input stems within each folder to avoid overwriting masks")
    if args.input_has_tissue_mask:
        for source in source_files:
            with tifffile.TiffFile(source) as image:
                series = image.series[0]
                if series.axes not in {"CYX", "YXC"}:
                    raise ValueError(f"Expected CYX or YXC for a tissue stack: {source}")
                count = series.shape[series.axes.index("C")]
                if not -count <= args.tissue_mask_index < count:
                    raise ValueError(f"Invalid tissue index for {source}")
                if args.tissue_mask_index % count in (args.nuclear_index, args.support_index):
                    raise ValueError(f"A fluorescence index selects the tissue mask in {source}")
    selected, coverage = choose(source_files, args.sample_size, args.sample_fraction, args.seed)
    if args.mode == "final":
        selected, coverage = source_files, "full"
    args.output_dir.mkdir(parents=True, exist_ok=True)
    manifest_path = args.output_dir / "segmentation_manifest.csv"
    if manifest_path.exists() and not args.overwrite:
        raise FileExistsError("Choose a new segmentation output directory, or pass --overwrite explicitly.")
    rows, metric_rows = [], []
    reuse_root = args.reuse_from.resolve() if args.reuse_from else None
    reuse_manifest = load_existing_manifest(reuse_root / "segmentation_manifest.csv") if reuse_root else {}
    if reuse_root and args.mode == "final" and any(m in previous_provenance["methods"] for m in methods):
        old_channels = previous_provenance.get("channel_selection")
        if old_channels != dict(nuclear_index=args.nuclear_index, support_index=args.support_index):
            raise ValueError("Channel selection changed. Rerun Step 3.")
        for k in ("input_has_tissue_mask", "tissue_mask_index", "pixel_size", "tissue_bbox_padding", "min_tissue_pixels"):
            if k == "pixel_size" and args.pixel_size is None and "instanseg" not in methods:
                continue
            if k in previous_provenance and previous_provenance[k] != getattr(args, k):
                raise ValueError(f"{k} changed. Rerun Step 3.")
    if reuse_root and ("cellsam" in methods and "cellsam" not in external_names
                       and any(k[0] == "cellsam" for k in reuse_manifest)):
        provenance = json.loads((reuse_root/"segmentation_provenance.json").read_text(encoding="utf-8"))
        previous_hash = (provenance.get("method_checkpoint_sha256", {}).get("cellsam")
                         or provenance.get("checkpoint_sha256"))
        requested = method_checkpoints.get("cellsam") or args.checkpoint
        digest = file_sha256_or_none(requested)
        if digest not in registry["cellsam"]["checkpoint_options"].values() or previous_hash != digest:
            raise ValueError("CellSAM checkpoint mismatch. Use matching weights or rerun Step 3.")
        if provenance.get("channel_selection") != dict(nuclear_index=args.nuclear_index, support_index=args.support_index):
            raise ValueError("CellSAM channel selection changed. Rerun Step 3.")
    for method in methods:
        for source in selected:
            rel = str(source.relative_to(args.input_dir))
            output_path = method_output(args.output_dir, method, source, args.input_dir,
                                        suffix="_cell_mask.tiff" if args.mode == "final" else "_mask.tiff")
            source_hash = sha256(source)
            reused = False
            reused_from = None
            if args.mode == "final" and reuse_root:
                old = reuse_manifest.get((method, rel))
                if old and old.get("source_sha256") == source_hash and old.get("status") == "ok" and Path(old.get("mask_path", "")).exists():
                    if old.get("mask_sha256") != sha256(Path(old["mask_path"])):
                        raise ValueError("Step 3 mask checksum mismatch: " + rel)
                    copy_mask(Path(old["mask_path"]), output_path)
                    old_nucleus = Path(old.get("nucleus_mask_path", ""))
                    if old.get("mask_pair_status") == "available" and not old_nucleus.is_file():
                        raise ValueError("Missing Step 3 nuclear mask: " + rel)
                    if old_nucleus.is_file():
                        if old.get("nucleus_sha256") and sha256(old_nucleus) != old["nucleus_sha256"]:
                            raise ValueError("Nuclear mask checksum mismatch: " + rel)
                        copy_mask(old_nucleus, nucleus_output(output_path))
                    reused = True; reused_from = old["mask_path"]
            try:
                if not reused:
                    info = run_one(method, source, output_path, nucleus_output(output_path), args, method_python, method_checkpoints, method_commands, precomputed, precomputed_nucleus, runtime_registry)
                else:
                    info = {"backend_status": "reused_from_step03", "reused_from": reused_from}
                    if nucleus_output(output_path).is_file():
                        info["nucleus_mask_path"] = str(nucleus_output(output_path))
                mask = np.squeeze(tifffile.imread(output_path))
                if mask.ndim != 2:
                    raise ValueError(f"Generated mask is not 2-D: {mask.shape}")
                nucleus_path = Path(info.get("nucleus_mask_path", "")) if info.get("nucleus_mask_path") else None
                if nucleus_path is None or not nucleus_path.is_file():
                    external_nucleus = find_matching_nucleus(args.nucleus_mask_dir.resolve() if args.nucleus_mask_dir else None, source, args.input_dir)
                    if external_nucleus is not None:
                        generated_nucleus = nucleus_output(output_path)
                        copy_mask(external_nucleus, generated_nucleus)
                        nucleus_path = generated_nucleus
                from segmentation_methods import validate_mask
                with tifffile.TiffFile(source) as image:
                    shape = image.series[0].shape
                    expected_shape = shape[:2] if image.series[0].axes in {"YXS", "YXC"} else shape[-2:]
                validate_mask(mask, expected_shape)
                if nucleus_path is not None and nucleus_path.is_file():
                    validate_mask(tifffile.imread(nucleus_path), expected_shape)
                pair_status = "available" if nucleus_path is not None and nucleus_path.is_file() else "missing"
                row = {"method": method, "relative_path": rel, "input_path": str(source), "mask_path": str(output_path),
                       "source_sha256": source_hash, "mask_sha256": sha256(output_path), "coverage": coverage,
                       "mode": args.mode, "status": "ok", "reused": reused,
                       "nuclear_index": args.nuclear_index, "support_index": args.support_index,
                       "nucleus_mask_path": str(nucleus_path) if nucleus_path else "",
                       "nucleus_sha256": sha256(nucleus_path) if pair_status == "available" else "", "mask_pair_status": pair_status, **mask_stats(mask), **info}
                gt = find_matching(args.ground_truth_dir.resolve() if args.ground_truth_dir else None, source, args.input_dir)
                try:
                    if gt is None and args.metrics in {"ground_truth", "both"}:
                        raise ValueError(f"No reference label for {rel}")
                    if gt and args.metrics in {"auto", "ground_truth", "both"}:
                        metrics = instance_metrics(load_gt(gt), mask)
                        metric_rows.append({"method": method, "relative_path": rel, "metric_source": "ground_truth", "metric_status": "ok", **metrics})
                    if args.metrics in {"cse", "both"} or (not gt and args.metrics == "auto" and args.evaluator_python and pair_status == "available"):
                        record = {"method": method, "relative_path": rel, "metric_source": "CellSegmentationEvaluator"}
                        if pair_status != "available":
                            record["metric_status"] = "not_applicable_no_nuclear_mask"
                        else:
                            cse_path = args.output_dir / "cse" / method / Path(rel).parent / (source.stem + "_cse.json")
                            cse_path.parent.mkdir(parents=True, exist_ok=True)
                            cse = run_cse(source, output_path, nucleus_path, args, cse_path)
                            record.update(metric_status="ok", nucleus_source=str(nucleus_path), **flatten_metrics(cse))
                        metric_rows.append(record)
                except Exception as metric_exc:
                    if not args.continue_on_error:
                        raise
                    row["metric_status"] = "failed"
                    row["metric_error"] = repr(metric_exc)
                    metric_rows.append({"method": method, "relative_path": rel, "metric_source": "CellSegmentationEvaluator" if (args.metrics in {"cse", "both"} or not gt) else "ground_truth",
                                        "metric_status": "failed", "error": repr(metric_exc)})
                rows.append(row)
            except Exception as exc:
                rows.append({"method": method, "relative_path": rel, "input_path": str(source), "source_sha256": source_hash,
                             "coverage": coverage, "mode": args.mode, "status": "failed", "error": repr(exc)})
                if not args.continue_on_error:
                    raise
    write_csv(manifest_path, rows)
    write_csv(args.output_dir / "metrics.csv", metric_rows)
    provenance = {
        **{k: getattr(args, k) for k in ("input_has_tissue_mask", "tissue_mask_index", "pixel_size", "tissue_bbox_padding", "min_tissue_pixels")},
        "schema_version": 3, "mode": args.mode, "methods": methods, "coverage": coverage,
        "source_count": len(source_files), "selected_count": len(selected), "seed": args.seed,
        "metrics": args.metrics, "ground_truth_dir": str(args.ground_truth_dir.resolve()) if args.ground_truth_dir else None,
        "registry": {method: runtime_registry[method] for method in methods},
        "method_python": method_python, "method_checkpoints": method_checkpoints,
        "method_checkpoint_sha256": {method: file_sha256_or_none(path) for method, path in method_checkpoints.items()},
        "method_commands": method_commands,
        "nucleus_mask_dir": str(args.nucleus_mask_dir.resolve()) if args.nucleus_mask_dir else None,
        "precomputed_nucleus": precomputed_nucleus,
        "channel_selection": {"nuclear_index": args.nuclear_index, "support_index": args.support_index},
        "checkpoint_path": args.checkpoint, "checkpoint_sha256": file_sha256_or_none(args.checkpoint),
    }
    (args.output_dir / "segmentation_provenance.json").write_text(json.dumps(provenance, indent=2) + "\n", encoding="utf-8")
    summary = {"mode": args.mode, "methods": methods, "rows": len(rows), "ok": sum(r.get("status") == "ok" for r in rows),
               "failed": sum(r.get("status") == "failed" for r in rows), "metrics": len(metric_rows),
               "paired_masks": sum(r.get("mask_pair_status") == "available" for r in rows), "coverage": coverage}
    (args.output_dir / "step03_or_step04_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
