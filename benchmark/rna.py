"""Orthogonal RNA readout on UnumLocalia's default Xenium boundaries."""
from pathlib import Path
from digest_stream import digest_stream
import argparse,sys,os,subprocess,zipfile,hashlib
import pandas as pd
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
SIGNATURE=ROOT/"benchmark/shared_three_marker_signature.csv"
PROTEINS=list(pd.read_csv(SIGNATURE).columns[2:])
MODULES={"B_RNA":["MS4A1","CD79A"],"T_myeloid_RNA":["CD3E","CD8A","CD68"],"Epithelial_RNA":["EPCAM","CDH1"]}

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("zip",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("--rscript",default="Rscript")
    p.add_argument("--sensitivity",action="store_true",help="Exclude objects zero in all three proteins")
    args=p.parse_args()
    with args.zip.open("rb") as f:
        if digest_stream(f,"md5").hexdigest()!="5d17e9daa5ee1490bfa4360e13a86929":
            raise ValueError("Unexpected archive")
    os.environ.update(R_PROFILE_USER=str(ROOT/"examples/core03/seed.R"),MPLBACKEND="Agg",OMP_NUM_THREADS="1")
    dest=args.output.resolve()
    dest.mkdir(parents=True)
    rows=[]
    status=[]
    with zipfile.ZipFile(args.zip) as z:
        members=sorted(n for n in z.namelist() if n.startswith("Cell_quantifications/core") and n.endswith(".csv"))
        if len(members)!=4:raise ValueError(members)
        for path in members:
            core=Path(path).stem[:6]
            d=dest/core
            d.mkdir()
            mapping={p+"_mean":p for p in PROTEINS}
            cols=["centroid_x","centroid_y","cell_id"]+list(mapping)
            x=pd.read_csv(z.open(path),usecols=cols+sum(MODULES.values(),[]))
            print(path,len(x),flush=True)
            x["unique_cell_id"]=core+"_"+x.cell_id.astype(str)
            data=x[cols+["unique_cell_id"]].rename(columns=mapping)
            data["slide_id"]="UnumLocalia"
            data["core_id"]=core
            zero=data[PROTEINS].eq(0).all(axis=1)
            status.append(dict(core=core,n=len(data),zero=int(zero.sum()),failed=False))
            if args.sensitivity:
                data=data[~zero]
                x=x[~zero]
            data.to_csv(d/"measurements.csv",index=False)
            with (d/"run.log").open("w") as f:
                subprocess.run([sys.executable,ROOT/"scripts/step09_prepare_celesta/scripts/prepare_celesta_input.py",
                    "--singlecell_csv",d/"measurements.csv","--signature_matrix",SIGNATURE,"--output_dir",d],
                    stdout=f,stderr=subprocess.STDOUT,check=True)
                result=subprocess.run([args.rscript,ROOT/"scripts/step10_celesta/run_celesta.R","--input_table",d/"celesta_input.csv",
                    "--signature_matrix",d/"celesta_signature_matrix.csv","--output_dir",d,"--project_title",core,
                    "--max_iteration","10","--cell_change_threshold","0.01"],stdout=f,stderr=subprocess.STDOUT)
                if result.returncode:
                    status[-1]["failed"]=True
                    print("FAILED",core,flush=True)
                    continue
            a=pd.read_csv(d/"celesta_cell_assignments.csv").rename(columns={"cell_id":"unique_cell_id"})
            if set(x.unique_cell_id)!=set(a.unique_cell_id): raise ValueError(core)
            x=x.merge(a,on="unique_cell_id",validate="1:1")
            for label,part in x.groupby("Final cell type"):
                row=dict(core=core,phenotype=label,n=len(part))
                for key,genes in MODULES.items():
                    if part[genes].isna().any().any() or (part[genes]<0).any().any(): raise ValueError(genes)
                    row[key]=int((part[genes].sum(axis=1)>0).sum())
                rows.append(row)
            pd.DataFrame(rows).to_csv(dest/"rna.csv",index=False)
    pd.DataFrame(status).to_csv(dest/"status.csv",index=False)
    print(pd.DataFrame(rows).to_string(index=False))
    if any(i["failed"] for i in status): raise SystemExit("At least one core failed. See status.csv and core logs.")
if __name__=="__main__": main()
