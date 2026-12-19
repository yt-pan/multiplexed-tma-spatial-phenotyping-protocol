"""Propagate a different instance map through Steps 5 and 7–11."""
import argparse,sys,os,subprocess,json
from pathlib import Path
import pandas as pd
import numpy as np
import tifffile as t
from score import compact,compare
ROOT=Path(__file__).resolve().parents[1]
E=ROOT/"examples/core03"
p=argparse.ArgumentParser(description=__doc__)
p.add_argument("crop",type=Path)
p.add_argument("swap",type=Path)
a=p.parse_args()
d=a.swap.resolve()
src=a.crop.resolve()
os.environ.update(MPLBACKEND="Agg",R_PROFILE_USER=str(E/"seed.R"))
panel=json.loads((E/"panel.json").read_text())
def run(i,*args):
    folder=next((ROOT/"scripts").glob(f"step{i:02}_*"))
    cmd=([sys.executable,next(folder.glob("scripts/*.py"))] if i<10 else
         [os.getenv("R_SCRIPT_BIN","Rscript"),next(folder.glob("*.R"))])
    with (d/f"{i}.log").open("w") as f:
        subprocess.run([*cmd,*args],stdout=f,stderr=subprocess.STDOUT,check=True)
def read(folder):
    return pd.read_csv(folder/"10_celesta/celesta_cell_assignments.csv",index_col=0)["Final cell type"]
if (d/"merged").exists():raise ValueError("Require a fresh swap output")
mask=d/"masks/DUCHINI2026"
out=d/"merged/DUCHINI2026"
run(5,"--raw_core_dir",src/"01_input/DUCHINI2026","--tissue_dir",src/"02_tissue/DUCHINI2026","--cell_mask_dir",mask,
    "--cell_mask_suffix","cpsam_mask.tiff","--output_dir",out,"--dye_map_json",ROOT/"data/input/metadata/dye_map_none.json","--n_workers","1")
run(7,"--input_dir",out,"--output_dir",d/"features","--dye_channels",",".join(panel["measurements"]),
    "--protein_channels=","--aggregations","top_50_mean","--n_workers","1")
run(8,"--input_csv",d/"features/singlecell_top_50_mean.csv","--marker_columns",",".join(panel["signature_markers"]),
    "--min_area","34","--max_area","2024","--output_dir",d/"qc")
run(9,"--singlecell_csv",d/"qc/filtered_singlecell.csv","--signature_matrix",E/"signature.csv","--output_dir",d/"prepared")
run(10,"--input_table",d/"prepared/celesta_input.csv","--signature_matrix",d/"prepared/celesta_signature_matrix.csv",
    "--output_dir",d/"10_celesta","--project_title","cpsam")
run(11,"--cell_assignment_csv",d/"10_celesta/celesta_cell_assignments.csv","--singlecell_csv",d/"qc/filtered_singlecell.csv",
    "--feature_cell_id_col","unique_cell_id","--output_dir",d/"11_export")
r=t.imread(next((src/"03_cellsam/DUCHINI2026").glob("*.tiff")))
s=t.imread(next(mask.glob("*.tiff")))
stats,_,_=compare(r,s)
ri,u,ra=compact(r)
si,v,sa=compact(s)
ij,c=np.unique(u*len(sa)+v,return_counts=True)
i,j=np.divmod(ij,len(sa))
ok=(i>0)&(j>0)&(2*c>ra[i]+sa[j]-c)
def align(folder,ids):
    y=read(folder)
    y.index=y.index.str.rsplit("_",n=1).str[-1].astype(int)
    return y.reindex(ids).reset_index(drop=True)
first=align(src,ri[i[ok]-1])
second=align(d,si[j[ok]-1])
valid=first.notna()&second.notna()
pd.crosstab(first.rename("CellSAM"),second.rename("Cellpose-SAM")).to_csv(d/"matched.csv")
pd.concat([read(src).value_counts().rename("CellSAM"),read(d).value_counts().rename("Cellpose-SAM")],axis=1).to_csv(d/"proportions.csv")
result=dict(cellsam=stats["nref"],cpsam=stats["npred"],matched=stats["tp"],both_retained=int(valid.sum()),same=int((first[valid]==second[valid]).sum()))
print(result)
(d/"agreement.json").write_text(json.dumps(result,indent=2))
