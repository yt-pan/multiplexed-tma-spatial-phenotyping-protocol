"""Compare the CellSAM v1.2 reference with a replay."""
from pathlib import Path
import argparse,json
import numpy as np
import pandas as pd
import tifffile as tif

p=argparse.ArgumentParser(description=__doc__)
p.add_argument("output",type=Path)
d=p.parse_args().output
ref=Path(__file__).resolve().parent/"reference"
summary=json.loads((d/"summary.json").read_text())
if summary["mode"]=="B1":
    raise ValueError("No B1 reference is distributed. Inspect the run summary and per-stage checks.")
name={"crop":"summary.json","full":"full.json"}[summary["mode"]]
expected=json.loads((ref/name).read_text())
for k,v in expected.items():
    if k!="timings" and summary.get(k)!=v:
        raise ValueError(f"{k} differs, expected {v}, observed {summary.get(k)}")
print("Counts, class distribution, image shape and label verification agree.")
if summary["mode"]=="crop":
    ref_mask=tif.imread(ref/"instances.tiff")
    mask=tif.imread(next((d/"04_cells/cellsam").rglob("*_cellsam_cell_mask.tiff")))
    if mask.dtype!=ref_mask.dtype or not np.array_equal(mask,ref_mask):
        raise ValueError("CellSAM label maps differ")
    with np.load(ref/"mask_stages.npz") as u,np.load(next((d/"02_qc").glob("*.npz"))) as v:
        for key in u:
            if not np.array_equal(u[key],v[key]):raise ValueError("Different tissue stage "+key)
    for path in ["07_features/singlecell_top_50_mean.csv","08_qc/filtered_singlecell.csv",
                 "09_prepared/celesta_input.csv","10_celesta/gmm_seeds.csv","11_export/scope_input.csv","spatial_phenotypes.csv"]:
        pd.testing.assert_frame_equal(pd.read_csv(ref/Path(path).name),pd.read_csv(d/path),rtol=1e-9,atol=1e-8)
    print("Exact tissue and instance maps. All six reference tables agree.")
