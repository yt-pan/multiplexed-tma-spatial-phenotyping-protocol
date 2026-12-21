import argparse
import os
import re
import sys

import tifffile
from pathlib import Path
import xml.etree.ElementTree as ET
import numpy as np
import pandas as pd


def parse_args():
    """Parses command-line arguments."""  
    parser = argparse.ArgumentParser(
        description="Parser for slide image dearraying from full-resolution OME CYX planes."  
    )
    parser.add_argument("--slide_image_path", type=str, required=True, help="Path to the slide image file.")  
    parser.add_argument("--dearray_coor_csv_path", type=str, required=True, help="Path to the dearray coordinates CSV file.")  
    parser.add_argument("--output_dir", type=str, required=True, help="Directory to store the output files.")  
    parser.add_argument("--n_workers", type=int, default=1, help="Maximum decoding threads per plane.")  
    parser.add_argument("--core", help="Extract a single literal Core ID from the table.")
    parser.add_argument("--allow-overlap",action="store_true",help="Permit intentionally overlapping crops. Do not pool them as independent cores.")
    return parser.parse_args()

def read_dearray_coordinates(csv_path):
    """Read core coordinates from the CSV file."""
    if not os.path.exists(csv_path):
        raise FileNotFoundError(f"Coordinates CSV file {csv_path} not found.")
    try:
        df = pd.read_csv(csv_path, dtype=str, keep_default_na=False)
        prefix = os.path.splitext(os.path.basename(csv_path))[0]
        coordinates = []
        seen_ids = set()
        for _, row in df.iterrows():
            core_id = row["Core ID"]
            x_range, y_range = row["x"].strip(), row["y"].strip()
            if not x_range and not y_range:
                continue
            if not x_range or not y_range:
                raise ValueError(f"Provide both coordinate ranges for core {core_id}. Use two blank ranges for a missing core.")
            if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", core_id):
                raise ValueError(f"Invalid core ID: {core_id!r}")
            if core_id.casefold() in seen_ids:
                raise ValueError(f"Duplicate core ID: {core_id}")
            seen_ids.add(core_id.casefold())
            x_min, x_max = map(int, x_range.split(":"))
            y_min, y_max = map(int, y_range.split(":"))
            coordinates.append({'core_id': core_id, 'x_min': x_min, 'x_max': x_max, 'y_min': y_min, 'y_max': y_max})  
        return prefix, coordinates
    except Exception as e:
        raise RuntimeError(f"Error reading coordinates CSV: {e}")

def main():
    a = parse_args()
    prefix, rows = read_dearray_coordinates(a.dearray_coor_csv_path)
    if a.core is not None:
        rows = [r for r in rows if r["core_id"] == a.core]
    if not rows:
        raise ValueError("No matching nonblank coordinate rows")
    dst = Path(a.output_dir) / prefix
    with tifffile.TiffFile(a.slide_image_path) as slide:
        s = slide.series[0]
        if s.axes != "CYX" or len(s.pages) != s.shape[0] or not slide.ome_metadata:
            raise ValueError("Expected a CYX OME-TIFF with one full-resolution page per channel")
        channels, h, w = s.shape
        px = ET.fromstring(slide.ome_metadata).find(".//{*}Pixels")
        names = [c.get("Name") for c in px.findall("{*}Channel")]
        if len(names) != channels or not all(names) or len(set(names)) != channels:
            raise ValueError("Provide distinct OME channel names")
        meta = {"axes":"CYX","Channel":{"Name":names}}
        for axis in "XY":
            key = "PhysicalSize" + axis
            if key in px.attrib:
                meta[key] = float(px.get(key))
                meta[key+"Unit"] = px.get(key+"Unit","µm")
        for r in rows:
            if not (0 <= r["x_min"] < r["x_max"] <= w and 0 <= r["y_min"] < r["y_max"] <= h):
                raise ValueError(f"Invalid bounds {r} for {s.shape}")
        for i, a1 in enumerate(rows):
            for a2 in rows[:i]:
                if not a.allow_overlap and all(max(a1[k+"_min"], a2[k+"_min"]) < min(a1[k+"_max"], a2[k+"_max"]) for k in "xy"):
                    raise ValueError(f"Overlapping core rectangles: {a1['core_id']} and {a2['core_id']}. Review the full-resolution coordinates.")
        dst.mkdir(parents=True, exist_ok=True)
        # Stream one plane into RAM and scatter the crops to disk-backed arrays.
        from tempfile import TemporaryDirectory
        with TemporaryDirectory(dir=dst) as scratch:
            crops = {}
            for r in rows:
                shape = (channels,r["y_max"]-r["y_min"],r["x_max"]-r["x_min"])
                crops[r["core_id"]] = np.memmap(Path(scratch)/r["core_id"],dtype=s.dtype,mode="w+",shape=shape)
            try:
                for i,page in enumerate(s.pages):
                    plane = page.asarray(maxworkers=max(1,a.n_workers))
                    for r in rows:
                        crops[r["core_id"]][i] = plane[r["y_min"]:r["y_max"],r["x_min"]:r["x_max"]]
                    del plane
                    print(f"Read channel {i+1}/{channels}",flush=True)
                for name in crops:
                    path = dst / f"{prefix}_{name}.tiff"
                    tifffile.imwrite(path, crops[name], ome=True, photometric="minisblack", metadata=meta)
                    print(path)
            finally:
                for name in crops:
                    crops[name]._mmap.close()

if __name__ == "__main__":
    main()
