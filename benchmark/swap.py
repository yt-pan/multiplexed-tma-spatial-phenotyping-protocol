"""Generate a tissue-clipped Cellpose-SAM mask for the Core03 crop."""
import argparse,sys,subprocess
from pathlib import Path
import tifffile as t
import numpy as np
p=argparse.ArgumentParser(description=__doc__)
p.add_argument("crop",type=Path)
p.add_argument("output",type=Path)
a=p.parse_args()
source=a.crop/"02_tissue/DUCHINI2026/DUCHINI2026_core03crop.tiff"
x=t.imread(source)
if x.shape!=(17,960,960): raise ValueError(x.shape)
keep=x[-1]>0
inputs=a.output/"inputs"
inputs.mkdir(parents=True)
np.savez(inputs/"core.npz",nuclear=x[0]*keep,CD45=x[13]*keep)
subprocess.run([sys.executable,Path(__file__).with_name("models.py"),"cpsam",inputs,a.output/"prediction"],check=True)
mask=t.imread(a.output/"prediction/core_CD45.tif")
mask[~keep]=0
dest=a.output/"masks/DUCHINI2026"
dest.mkdir(parents=True)
t.imwrite(dest/(source.stem+"_cpsam_mask.tiff"),mask)
print("Cellpose-SAM objects after clipping",np.count_nonzero(np.unique(mask)))

