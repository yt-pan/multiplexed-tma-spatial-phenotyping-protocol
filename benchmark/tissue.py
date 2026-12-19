"""Stress test only. Square fields have no independent background/blur map."""
import argparse,sys,subprocess
from pathlib import Path
import numpy as np
import pandas as pd
import tifffile as tif
from scipy import ndimage as ndi
from prepare import fetch
root=Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser(description=__doc__)
p.add_argument("src",type=Path)
p.add_argument("output",type=Path)
a=p.parse_args()
fetch(a.src,"Lunaphore")
a.output.mkdir(parents=True)
rows=[]
for k in ["22","58","93"]:
    name=f"Lunaphore-Breast Cancer_NS{k}"
    with (a.output/f"{k}.log").open("w") as f:
        subprocess.run([sys.executable,root/"scripts/step02_tissue_segmentation/scripts/tissue_seg_append_mask.py",
             "--input_dir",a.src,"--file_pattern",name+".tif","--output_dir",a.output/"images",
             "--qc_dir",a.output/k,"--use_all_channels_for_tissue","--tissue_percentile_low","1",
             "--tissue_percentile_high","99","--tissue_channel_aggregation","rms","--blur_threshold","0.005",
             "--max_tissue_fraction_sauvola","0.85","--n_workers","1"],check=True,stdout=f,stderr=subprocess.STDOUT)
    ref=tif.imread(a.src/f"Lunaphore-Breast Cancer_NS-{k}_GTLabelImage.tif")
    masks=np.load(next((a.output/k).glob("*.npz")))
    for stage in ["initial","final"]:
        mask=masks[stage]
        ids=np.unique(ref[ref>0])
        frac=ndi.mean(mask.astype(float),ref,ids)
        row=dict(field="NS"+k,stage=stage,pixels=int(mask.sum()),ref_pixels=int((ref>0).sum()),
              retained_ref_pixels=int(mask[ref>0].sum()),n=len(ids),below_half=int((frac<.5).sum()),lost=int((frac==0).sum()))
        print(row,flush=True)
        rows.append(row)
pd.DataFrame(rows).to_csv(a.output/"retention.csv",index=False)
