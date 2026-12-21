"""Run the documented Core03 workflow on a verified, pre-dearrayed input."""

import argparse
import hashlib
import json
import os
import sys
from pathlib import Path
import subprocess
import time
import psutil
import shutil
import xml.etree.ElementTree as ET

import numpy as np
import pandas as pd
import tifffile


EXAMPLE = Path(__file__).resolve().parent
ROOT = EXAMPLE.parents[1]
SLIDE = "DUCHINI2026"
sys.path.insert(0, str(ROOT / "scripts/step03_cell_segmentation/scripts"))
from segmentation_methods import DEFAULT_METHODS
from run_segmentation_benchmark import choose_best_method


CELLSAM_DEFAULT_MODEL = Path.home()/".deepcell/models/cellsam_v1.2/cellsam_general.pt"
CELLSAM_V12_CHECKPOINTS = {
    "e3e3b5ab41cd35fa80d7442fa83f0c092ddffabe2468c016590b9dfc1b5ddd3e": "cellsam_general.pt",
    "daf54067939cc982303124f6fd98b96d481d1bc82d458fd5a5c39b7e6db49f8e": "cellsam_extra.pt",
}


def file_sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def run(args, output, stage, command):
    log = output / "logs" / f"{stage}.log"
    log.parent.mkdir(parents=True, exist_ok=True)
    env = os.environ.copy()
    env["PYTHON_BIN"]=Path(os.sys.executable).as_posix()
    if env.get("CELLSAM_PYTHON_BIN"):
        env["CELLSAM_PYTHON_BIN"]=Path(env["CELLSAM_PYTHON_BIN"]).as_posix()
    env["PYTHONUTF8"]="1"
    env.setdefault("MPLBACKEND", "Agg")
    env.setdefault("OMP_NUM_THREADS", "2")
    env.setdefault("OPENBLAS_NUM_THREADS", "2")
    env.setdefault("MKL_NUM_THREADS", "2")
    env["R_PROFILE_USER"] = str(EXAMPLE / "seed.R")
    print(f"Running step {stage}: {log}", flush=True)
    command = [str(part) for part in command]
    with log.open("w", encoding="utf-8") as handle:
        handle.write(json.dumps(command) + "\n")
        handle.flush()
        started = time.monotonic()
        result = subprocess.Popen(command, cwd=ROOT, env=env, stdout=handle, stderr=subprocess.STDOUT)
        proc=psutil.Process(result.pid)
        peak=0
        while result.poll() is None:
            try:
                group=[proc]+proc.children(recursive=True)
                peak=max(peak,sum(p.memory_info().rss for p in group if p.is_running()))
            except (psutil.NoSuchProcess,psutil.AccessDenied):
                pass
            time.sleep(.2)
    report = {"sampled_tree_RSS_MiB": round(peak/2**20), "seconds": round(time.monotonic() - started, 2), "exit": result.returncode}
    log.with_suffix(".json").write_text(json.dumps(report) + "\n", encoding="utf-8")
    if result.returncode:
        raise SystemExit(f"Step {stage} failed with exit code {result.returncode}. See {log}.")
    return report


def prepare(source, target, full):
    provenance = json.loads((EXAMPLE / "download.json").read_text(encoding="utf-8"))
    with source.open("rb") as handle:
        digest = file_sha256(source)
    if digest != provenance["sha256"]:
        raise ValueError("Source SHA-256 disagrees with the recorded Core03 member.")
    target.parent.mkdir(parents=True)
    if full:
        import shutil

        shutil.copyfile(source, target)
        return
    bounds = json.loads((EXAMPLE / "input_bounds.json").read_text(encoding="utf-8"))["crop_bounds_xyxy"]
    x0, y0, x1, y1 = bounds
    with tifffile.TiffFile(source) as image:
        series = image.series[0]
        if series.axes != "CYX":
            raise ValueError(f"Expected a CYX source. Found {series.axes}.")
        pixels = ET.fromstring(image.ome_metadata).find(".//{*}Pixels")
        names = [c.attrib["Name"] for c in pixels.findall("{*}Channel")]
        crop = np.stack([page.asarray()[y0:y1, x0:x1].copy() for page in series.pages])
        calibration = {f"PhysicalSize{axis}": float(pixels.attrib[f"PhysicalSize{axis}"]) for axis in "XY"}
        for axis in "XY":
            unit = f"PhysicalSize{axis}Unit"
            if unit in pixels.attrib:
                calibration[unit] = pixels.attrib[unit]
    tifffile.imwrite(target, crop, ome=True, photometric="minisblack",
                     metadata={"axes": "CYX", "Channel": {"Name": names}, **calibration})


def verify(output, folders, filename, stem, panel, full, timings, final_method):
    raw, tissue, mask, merged, features, qc, prepared, assignments = folders
    original_labels = tifffile.imread(mask / f"{stem}_{final_method}_cell_mask.tiff")
    counts = np.bincount(original_labels.ravel())
    ids = np.flatnonzero(counts[1:]) + 1
    with tifffile.TiffFile(merged / filename) as image, tifffile.TiffFile(raw / filename) as source:
        src_pixels = ET.fromstring(source.ome_metadata).find(".//{*}Pixels")
        dst_pixels = ET.fromstring(image.ome_metadata).find(".//{*}Pixels")
        original_names = [node.get("Name") for node in src_pixels.findall("{*}Channel")]
        names = [node.get("Name") for node in dst_pixels.findall("{*}Channel")]
        expected = original_names + ["tissue_mask", "tissue_boundary", "cell_mask", "cell_boundary"]
        nuclear_file = mask / f"{stem}_{final_method}_nucleus_mask.tiff"
        if nuclear_file.is_file():
            expected[-2:-2] = ["nucleus_mask", "nucleus_boundary"]
        if names != expected or image.series[0].shape != (len(expected), *original_labels.shape):
            raise ValueError("Merged OME axes, dimensions, or channel names differ from expected.")
        if any(src_pixels.get(key+"Unit","µm") != dst_pixels.get(key+"Unit","µm") or float(src_pixels.attrib[key]) != float(dst_pixels.attrib[key])
               for key in ("PhysicalSizeX", "PhysicalSizeY")):
            raise ValueError("Merged OME pixel size differs from the source.")
        pages = image.series[0].pages
        if not np.array_equal(pages[names.index("cell_mask")].asarray(), original_labels):
            raise ValueError("Merged labels differ from the CellSAM input.")
        for before, after in zip(source.series[0].pages, pages):
            if not np.array_equal(before.asarray(), after.asarray()):
                raise ValueError("An original intensity channel changed during merging.")
        dtype = str(image.series[0].dtype)
        if nuclear_file.is_file() and not np.array_equal(pages[names.index("nucleus_mask")].asarray(), tifffile.imread(nuclear_file)):
            raise ValueError("Nuclear IDs changed in Step 5")
        region = pages[names.index("tissue_mask")].asarray() > 0
        tissue_pixels = int(region.sum())
    measurements = pd.read_csv(features / "singlecell_top_50_mean.csv").sort_values("cell_id")
    if not np.array_equal(measurements["cell_id"], ids) or not np.array_equal(measurements["cell_area"], counts[ids]):
        raise ValueError("Step 07 instance IDs or areas differ from the original mask.")
    if not np.isfinite(measurements[panel["measurements"]].to_numpy()).all():
        raise ValueError("Step 07 marker features contain missing or nonfinite measurements.")
    kept = pd.read_csv(qc / "filtered_singlecell.csv")
    phenotypes = pd.read_csv(assignments / "celesta_cell_assignments.csv")
    if len(kept) != len(phenotypes) or set(kept["unique_cell_id"]) != set(phenotypes["cell_id"]):
        raise ValueError("CELESTA assignment IDs differ from the QC cohort.")
    spatial = kept[["slide_id", "core_id", "cell_id", "unique_cell_id", "centroid_x", "centroid_y"]].merge(
        phenotypes[["cell_id", "Final cell type"]].rename(columns={"cell_id": "unique_cell_id"}),
        on="unique_cell_id", validate="one_to_one",
    )
    export=pd.read_csv(output/"11_export/scope_input.csv").set_index("CellID")
    if not export.index.is_unique or set(export.index)!=set(spatial.unique_cell_id):
        raise ValueError("Step 11 changed cell identity")
    aligned=export.loc[spatial.unique_cell_id]
    if (not np.allclose(aligned[["X","Y"]],spatial[["centroid_x","centroid_y"]],atol=1e-8,rtol=0)
        or not np.array_equal(aligned.Celltype,spatial["Final cell type"])):
        raise ValueError("Step 11 changed coordinates or labels")
    geometry_file,=list((output/f"04_qc/geometry/{final_method}").rglob("*.csv"))
    geometry=pd.read_csv(geometry_file).set_index("cell_id",verify_integrity=True)
    if set(geometry.index)!=set(ids):raise ValueError("Step 4 ID mismatch")
    retained=geometry.loc[spatial.cell_id]
    if not np.allclose(retained[["centroid_x","centroid_y"]],spatial[["centroid_x","centroid_y"]],atol=1e-8,rtol=0):
        raise ValueError("Step 4 and spatial coordinates disagree")
    retained=retained.copy()
    retained.insert(0,"unique_cell_id",spatial.unique_cell_id.to_numpy())
    retained.to_csv(output/"retained_geometry.csv")
    offset = [0, 0] if full else [650, 1510]
    spatial["source_core_x_px"] = spatial["centroid_x"] + offset[0]
    spatial["source_core_y_px"] = spatial["centroid_y"] + offset[1]
    spatial["source_core_x_um"] = spatial["source_core_x_px"] * float(src_pixels.attrib["PhysicalSizeX"])
    spatial["source_core_y_um"] = spatial["source_core_y_px"] * float(src_pixels.attrib["PhysicalSizeY"])
    if panel.get("slide_origin"):
        for i,axis in enumerate("xy"):
            spatial[f"slide_{axis}_px"]=spatial[f"centroid_{axis}"]+panel["slide_origin"][i]
            spatial[f"slide_{axis}_um"]=spatial[f"slide_{axis}_px"]*float(src_pixels.attrib[f"PhysicalSize{axis.upper()}"])
    spatial.to_csv(output / "spatial_phenotypes.csv", index=False)
    inside = np.bincount(original_labels[region], minlength=len(counts))
    overlap = measurements[["unique_cell_id", "cell_id", "cell_area"]].copy()
    overlap["fraction_inside_tissue"] = inside[ids] / counts[ids]
    overlap["centroid_inside_tissue"] = region[measurements.centroid_y.round().astype(int), measurements.centroid_x.round().astype(int)]
    overlap["retained"] = overlap.unique_cell_id.isin(spatial.unique_cell_id)
    overlap.to_csv(output/"tissue_overlap.csv",index=False)
    summary = {
        "mode": "B1" if panel.get("slide_origin") else ("full" if full else "crop"), "shape_yx": list(original_labels.shape),
        "tissue_pixels": tissue_pixels, "tissue_fraction_of_image": tissue_pixels / original_labels.size,
        "segmented_cells": len(ids), "maximum_label": int(original_labels.max()), "merged_dtype": dtype,
        "label_pixels_and_original_channels_verified": True, "retained_cells": len(kept),
        "removed_cells": len(measurements) - len(kept),
        "phenotype_counts": phenotypes["Final cell type"].value_counts().to_dict(),
        "final_method": final_method,
        "retained_outside_tissue": int(((overlap.fraction_inside_tissue == 0) & overlap.retained).sum()),
        "timings": timings,
    }
    (output / "summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, help="Original Core03 member or lung slide. Omit to use the bundled crop.")
    parser.add_argument("--output", type=Path, required=True, help="New run directory")
    parser.add_argument("--b1", action="store_true", help="Start at Step 1 with the 21-channel Navikas slide")
    parser.add_argument("--full", action="store_true", help="Run the complete source core rather than the 960 px crop")
    parser.add_argument("--bash", default="bash", help="Bash executable")
    parser.add_argument("--rscript", default=os.environ.get("R_SCRIPT_BIN", "Rscript"))
    parser.add_argument("--mediar-root", default=os.environ.get("MEDIAR_ROOT"))
    parser.add_argument("--model", default=None, help="Optional CellSAM v1.2 checkpoint path")
    parser.add_argument("--benchmark-methods", default=None,
                        help="Optional Step 3 methods, for example cellsam,cellpose_sam,cellpose,stardist,mediar")
    parser.add_argument("--benchmark-sample-size", type=int, default=None)
    parser.add_argument("--benchmark-sample-fraction", type=float, default=None)
    parser.add_argument("--benchmark-ground-truth-dir", type=Path, default=None)
    parser.add_argument("--benchmark-evaluator-python", default=None)
    parser.add_argument("--benchmark-method-python", action="append", default=[])
    parser.add_argument("--final-method", default="watershed",
                        help="Method used for the Step 4 mask. The bundled route uses seeded watershed.")
    parser.add_argument("--benchmark-metrics", choices=["auto", "ground_truth", "cse", "both", "none"], default="auto")
    args = parser.parse_args()
    output = args.output.resolve()
    if output.exists():
        parser.error("--output must be a new directory to prevent reuse of stale output files")
    if (args.b1 or args.full) and not args.source:
        parser.error("--b1 and --full require --source")
    if args.b1:
        args.full=True
    panel = json.loads((EXAMPLE / ("b1.json" if args.b1 else "panel.json")).read_text(encoding="utf-8"))
    stem = f"{SLIDE}_core03" + ("" if args.full else "crop")
    slide = "TMA_downstream_analysis" if args.b1 else SLIDE
    if args.b1:
        stem=slide+"_B1"
    filename = stem + ".tiff"
    raw = output / "01_input" / slide
    tissue = output / "02_tissue" / slide
    benchmark = output / "03_benchmark"
    merged = output / "05_merged" / slide
    features, qc, prepared, assignments = (output / name for name in
        ("07_features", "08_qc", "09_prepared", "10_celesta"))
    timings={}
    signature=EXAMPLE/"signature.csv"
    if args.b1:
        signature=ROOT/"data/input/celesta/celesta_signature_matrix.csv"
        timings["01"]=run(args,output,"01",[args.bash,"scripts/step01_dearray/run_step01_dearray.sh",
            "--slide_image_path",args.source.resolve(),"--dearray_coor_csv_path",ROOT/f"data/input/core_coordinates/{slide}.csv",
            "--core","B1","--output_dir",raw.parent,"--n_workers",1])
        with tifffile.TiffFile(raw/filename) as im:
            pixels=ET.fromstring(im.ome_metadata).find(".//{*}Pixels")
            if (im.series[0].shape!=(21,4110,4110) or [c.get("Name") for c in pixels.findall("{*}Channel")]!=panel["measurements"]
                or any(abs(float(pixels.get("PhysicalSize"+k))-.23)>1e-6 for k in "XY")):
                raise ValueError("Unexpected B1 geometry, calibration or channels")
    elif args.source:
        prepare(args.source.resolve(), raw / filename, args.full)
    else:
        bundled=EXAMPLE/"crop.ome.tif"
        with bundled.open("rb") as f:
            if file_sha256(bundled)!="33e9a557aec35aa6dc6d4d340757096d76c28e6d27db5cb8419a560775fc07e9":
                raise ValueError("Unexpected bundled crop")
        raw.mkdir(parents=True)
        shutil.copyfile(bundled,raw/filename)
    select = ",".join(panel["signature_markers"])
    final_method = args.final_method.lower()
    if final_method not in (*DEFAULT_METHODS, "auto"):
        parser.error("Select auto or one of " + ", ".join(DEFAULT_METHODS))
    if final_method == "auto" and not (args.benchmark_methods and args.benchmark_ground_truth_dir):
        parser.error("Automatic selection needs a Step 3 comparison with reference labels.")
    envs = Path(os.environ.get("COMET_TMA_ENV_ROOT", Path.home()/".cache/comet-tma/envs"))
    interpreters = list(args.benchmark_method_python)
    for method, envname in (("cellsam","cellsam"),("cellpose_sam","cellpose"),("cellpose","cellpose-legacy"),
                            ("stardist","stardist"),("mediar","mediar"),("instanseg","instanseg")):
        interpreter = envs/envname/"bin/python"
        if method == "cellsam" and os.environ.get("CELLSAM_PYTHON_BIN"):
            interpreter = Path(os.environ["CELLSAM_PYTHON_BIN"])
        if interpreter.is_file() and not any(item.startswith(method+"=") for item in interpreters):
            interpreters.append(f"{method}={interpreter}")
    method_options = ["--pixel-size", "0.23" if args.b1 else "0.28",
                      "--mediar-root", args.mediar_root or envs/"mediar-source"]
    for interpreter in interpreters:
        method_options.extend(["--method-python", interpreter])

    weights = None
    if final_method == "cellsam" or {"all","cellsam"}.intersection((args.benchmark_methods or "").split(",")):
        weights=Path(args.model).resolve() if args.model else CELLSAM_DEFAULT_MODEL
        if not weights.exists():
            raise FileNotFoundError(
                f"CellSAM v1.2 checkpoint not found: {weights}. Pass --model with cellsam_general.pt or cellsam_extra.pt."
            )
        digest=file_sha256(weights).lower()
        if digest not in CELLSAM_V12_CHECKPOINTS:
            expected=", ".join(f"{name} ({hash_value})" for hash_value,name in CELLSAM_V12_CHECKPOINTS.items())
            raise ValueError(f"Use a tested CellSAM v1.2 checkpoint. Expected SHA-256 values: {expected}")
    jobs = [("02", "tissue_segmentation/run_step02_tissue_segmentation.sh",
             ["--input_dir", raw, "--output_dir", tissue, "--qc_dir", output / "02_qc",
              "--dapi_index", 0, "--use_all_channels_for_tissue", "--tissue_channel_indices",
              ",".join(map(str, panel["tissue_channel_indices"])), "--tissue_percentile_low", 1,
              "--tissue_percentile_high", 99, "--tissue_channel_aggregation", "rms",
              "--blur_threshold", 0.005, "--max_tissue_fraction_sauvola", 0.85, "--n_workers", 1])]
    stage, wrapper, options = jobs.pop()
    timings[stage] = run(args, output, stage, [args.bash, f"scripts/step{stage}_{wrapper}", *options])
    if args.benchmark_methods:
        benchmark_options = ["--input-dir", tissue, "--output-dir", benchmark, "--methods", args.benchmark_methods,
                             "--metrics", args.benchmark_metrics, "--input-has-tissue-mask", "--nuclear-index", panel["dapi_index"],
                             "--support-index", panel["support_index"], "--tissue-mask-index", -1]
        if args.benchmark_sample_size is not None:
            benchmark_options += ["--sample-size", args.benchmark_sample_size]
        if args.benchmark_sample_fraction is not None:
            benchmark_options += ["--sample-fraction", args.benchmark_sample_fraction]
        if args.benchmark_ground_truth_dir:
            benchmark_options += ["--ground-truth-dir", args.benchmark_ground_truth_dir.resolve()]
        if args.benchmark_evaluator_python:
            benchmark_options += ["--evaluator-python", args.benchmark_evaluator_python]
        if weights:
            benchmark_options += ["--checkpoint", weights]
        timings["03"] = run(args, output, "03", [args.bash, "scripts/step03_cell_segmentation/run_step03_segmentation_benchmark.sh",
                                                *benchmark_options, *method_options])
        if final_method == "auto":
            final_method = choose_best_method(benchmark)
    mask = output / "04_cells" / final_method
    final_options = ["--input-dir", tissue, "--output-dir", output / "04_cells", "--final-method", final_method,
                     "--metrics", "none", "--input-has-tissue-mask", "--nuclear-index", panel["dapi_index"],
                     "--support-index", panel["support_index"], "--tissue-mask-index", -1]
    if args.benchmark_methods:
        final_options += ["--reuse-from", benchmark]
    if final_method == "cellsam":
        final_options += ["--checkpoint", weights]
    timings["04"] = run(args, output, "04", [args.bash, "scripts/step04_segmentation_benchmark/run_step04_cell_segmentation.sh",
                                             *final_options, *method_options])
    nuclear_options = ["--nucleus_mask_dir", mask] if (mask/f"{stem}_{final_method}_nucleus_mask.tiff").exists() else []
    jobs += [
        ("05", "merge_channels/run_step05_merge_channels.sh",
         ["--raw_core_dir", raw, "--tissue_dir", tissue, "--cell_mask_dir", mask,
          "--cell_mask_suffix", f"{final_method}_cell_mask.tiff", "--output_dir", merged, "--qc_dir", output / "05_qc", "--dye_map_json",
          ROOT / "data/input/metadata/dye_map_none.json", "--n_workers", 1, *nuclear_options]),
        ("07", "single_cell_features/run_step07_single_cell_features.sh",
         ["--input_dir", merged, "--file_pattern", filename, "--output_dir", features,
          "--aggregations", "top_50_mean", "--n_workers", 1]),
        ("08", "cell_qc_normalization/run_step08_cell_qc_normalization.sh",
         ["--input_csv", features / "singlecell_top_50_mean.csv", "--output_dir", qc,
          "--marker_columns", select, "--min_area", panel["min_area_px"], "--max_area", panel["max_area_px"],
          "--max_marker_missing_fraction", 0.5]),
        ("09", "prepare_celesta/run_step09_prepare_celesta.sh",
         ["--singlecell_csv", qc / "filtered_singlecell.csv", "--signature_matrix", signature,
          "--output_dir", prepared]),
    ]
    timings["06"]={"status":"skipped, no calibrated pairs"}
    for stage, wrapper, options in jobs:
        timings[stage] = run(args, output, stage, [args.bash, f"scripts/step{stage}_{wrapper}", *options])
    timings["04_qc"] = run(args, output, "04_qc", [args.bash, "scripts/step04_segmentation_benchmark/run_step04_segmentation_benchmark.sh",
        "--file_pattern", "*_cell_mask.tiff", "--mask_dir", f"{final_method}={mask}", "--image_dir", raw, "--output_dir", output / "04_qc"])
    timings["10"] = run(args, output, "10", [args.rscript, "scripts/step10_celesta/run_celesta.R",
        "--input_table", prepared / "celesta_input.csv", "--signature_matrix", prepared / "celesta_signature_matrix.csv",
        "--output_dir", assignments, "--project_title", stem, "--max_iteration", 10,
        "--cell_change_threshold", 0.01])
    cohort=pd.read_csv(qc/"filtered_singlecell.csv",dtype={"core_id":str,"slide_id":str})
    cohort["unique_core_id"]=cohort.slide_id+"_"+cohort.core_id
    cohort.to_csv(qc/"for_export.csv",index=False)
    timings["11"]=run(args,output,"11",[args.rscript,"scripts/step11_scope_analysis/prepare_scope_input.R",
        "--cell_assignment_csv",assignments/"celesta_cell_assignments.csv","--singlecell_csv",qc/"for_export.csv",
        "--output_dir",output/"11_export","--assignment_cell_id_col","cell_id","--feature_cell_id_col","unique_cell_id",
        "--image_col","unique_core_id","--phenotype_col","Final cell type","--x_col","centroid_x","--y_col","centroid_y"])
    verify(output, (raw, tissue, mask, merged, features, qc, prepared, assignments), filename, stem,
           panel, args.full, timings, final_method)


if __name__ == "__main__":
    main()
