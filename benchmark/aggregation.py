"""Feature sensitivity on a common set of QC-retained IDs. No refitting."""
import sys,subprocess,argparse
import numpy as np
import pandas as pd
from pathlib import Path
from scipy.stats import spearmanr
p=argparse.ArgumentParser(description=__doc__)
p.add_argument("crop",type=Path)
p.add_argument("output",type=Path)
a=p.parse_args()
root=Path(__file__).resolve().parents[1]
a.output.mkdir(parents=True)
markers=["DAPI","CD45 - TRITC","CD20 - TRITC","E-Cadherin - TRITC","vimentin - TRITC","CK8 - TRITC"]
subprocess.run([sys.executable,root/"scripts/step07_single_cell_features/scripts/extract_single_cell_features.py",
    "--input_dir",a.crop/"05_merged/DUCHINI2026","--output_dir",a.output,"--n_workers","1",
    "--aggregations","mean,median,top_50_mean","--dye_channels",",".join(markers),"--protein_channels="],check=True)
ids=pd.read_csv(a.crop/"08_qc/filtered_singlecell.csv").unique_cell_id
m={k:pd.read_csv(a.output/f"singlecell_{k}.csv",index_col="unique_cell_id").loc[ids,markers] for k in ["mean","median","top_50_mean"]}
assert all(d.index.is_unique and np.isfinite(d.to_numpy()).all() for d in m.values())
rows=[]
for name in markers:
    z=m["top_50_mean"][name]
    rows.append([name,len(z),z.median(),*[v for k in ["mean","median"] for v in [m[k][name].median(),spearmanr(z,m[k][name]).statistic]]])
out=pd.DataFrame(rows,columns=["marker","n","top50","mean","rho_mean","median","rho_median"])
out.to_csv(a.output/"aggregation.csv",index=False)
print(out.to_string(index=False))
