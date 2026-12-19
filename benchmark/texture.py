"""Controlled texture stress test. This is not an annotation of natural defocus."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np
import tifffile as tif
import pandas as pd
from scipy.ndimage import gaussian_filter
import argparse,subprocess,sys,os
root=Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser(description=__doc__)
p.add_argument("work",type=Path,help="Contains he and tissue from the breast benchmark")
p.add_argument("out",type=Path)
p.add_argument("--jobs",type=int,default=1)
a=p.parse_args()
w=a.work.resolve()
out=a.out.resolve()
out.mkdir(parents=True)
def test(pair):
    f,sigma=pair
    name=f"Lunaphore-Breast Cancer_NS{f}"
    ref=tif.imread(w/f"he/Lunaphore-Breast Cancer_NS-{f}_GTLabelImage.tif")
    base=np.load(next((w/f"tissue/{f}").glob("*.npz")))
    # Restrict evaluation to known cell pixels initially selected in the source.
    roi=(ref>0)&base["initial"]
    if sigma:
        v=tif.imread(w/f"he/{name}.tif")
        if v.ndim!=3 or v.shape[1:]!=(1024,1024) or v.dtype!=np.uint16:raise ValueError(v.shape)
        for plane in v:
            g=gaussian_filter(plane.astype(float),sigma,mode="reflect")
            plane[256:768,256:768]=np.rint(g[256:768,256:768]).astype(v.dtype)
        d=out/f"NS{f}_sigma{sigma}"
        src=d/"input"
        src.mkdir(parents=True)
        tif.imwrite(src/f"{name}.tif",v,photometric="minisblack",metadata={"axes":"CYX"})
        with (d/"stage.log").open("w") as log:
            subprocess.run([sys.executable,root/"scripts/step02_tissue_segmentation/scripts/tissue_seg_append_mask.py",
                "--input_dir",src,"--file_pattern",name+".tif","--output_dir",d/"images","--qc_dir",d/"qc",
                "--use_all_channels_for_tissue","--tissue_percentile_low","1","--tissue_percentile_high","99",
                "--tissue_channel_aggregation","rms","--blur_threshold","0.005","--max_tissue_fraction_sauvola",
                "0.85","--n_workers","1"],check=True,stdout=log,stderr=subprocess.STDOUT,env=dict(os.environ,MPLBACKEND="Agg"))
        m=np.load(next((d/"qc").glob("*.npz")))
    else:m=base
    inside=np.zeros_like(roi)
    inside[304:720,304:720]=True
    outside=np.ones_like(roi)
    outside[208:816,208:816]=False
    rows=[]
    for label,site in [("inner",inside),("outer",outside)]:
        keep=roi&site
        rows.append([f"NS{f}",sigma,label,int(keep.sum()),int((keep&m["blur"]).sum()),int((keep&~m["initial"]).sum()),int((keep&~m["final"]).sum())])
    return rows
with ThreadPoolExecutor(a.jobs) as pool:
    data=[r for results in pool.map(test,[(k,s) for s in [0,3,6] for k in ["22","58","93"]]) for r in results]
df=pd.DataFrame(data,columns=["field","sigma","region","reference_pixels","low_texture","excluded_initial","excluded_final"])
df.to_csv(out/"texture.csv",index=False)
print(df.groupby(["sigma","region"]).sum(numeric_only=True))
