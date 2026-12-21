"""Rebuild or verify the paired COMET–Xenium diagnostic. See PUBLIC_DESIGN.md."""
import argparse, hashlib, tempfile
from pathlib import Path
from digest_stream import digest_stream
import numpy as np
import pandas as pd
import tifffile
from project_rna import projection
from rna import MODULES

HERE=Path(__file__).resolve().parent
B=("CD22","CD79B","BLK","BANK1")
T=("CD2","CD3E","CD3G","CD8A")
GENES=tuple(dict.fromkeys(B+T+tuple(sum(MODULES.values(),[]))))
from refit import LABELS
STATES=["B_only","T_only","mixed","insufficient"]
RUNS=["full","crop","swap"]
OFFSETS=[(0,0),(-50,0),(50,0),(0,-50),(0,50)]
SOURCE="64352602942778998d3ea850ac10eb8595ef8b12dc059ffd99dc7ced8e7e99a2"

def build(a):
    src=a.build
    dest=a.output
    if not all([a.full,a.crop,a.swap]):raise ValueError("Specify --full --crop --swap")
    project,_=projection(src)
    f=src/"xenium/transcripts.parquet"
    with f.open("rb") as stream:
        if digest_stream(stream,"sha256").hexdigest()!=SOURCE:raise ValueError("Transcript SHA mismatch")
    tx=pd.read_parquet(f,columns=["feature_name","x_location","y_location","qv"])
    tx=tx[tx.feature_name.isin(GENES)]
    xy=project(tx[["x_location","y_location"]].to_numpy(dtype=float)/.2125)
    if not np.isfinite(xy).all() or tx.qv.isna().any():raise ValueError("Invalid projection")
    dest.mkdir(parents=True)
    np.savez_compressed(dest/"points.npz",xy=np.floor(xy).astype(np.int32),
                        gene=pd.Categorical(tx.feature_name,categories=GENES).codes,
                        names=np.array(GENES),q20=(tx.qv.to_numpy()>=20))
    for run in RUNS:
        root=getattr(a,run)
        mask,=list((root/("masks" if run=="swap" else "04_cells/cellsam")).rglob("*_mask.tiff"))
        m=tifffile.imread(mask)
        c=pd.read_csv(root/"10_celesta/celesta_cell_assignments.csv")
        ids=c.cell_id.str.rsplit("_",n=1).str[-1].astype(int).to_numpy()
        np.savez_compressed(dest/(run+".npz"),mask=m,ids=ids,labels=c["Final cell type"].to_numpy(dtype="U"))
    compute(dest,dest)

def compute(src,out):
    with np.load(src/"points.npz",allow_pickle=False) as data:
        xy,genes,q=data["xy"],data["gene"],data["q20"]
        if tuple(data["names"])!=GENES or set(genes)!=set(range(len(GENES))):raise ValueError("Invalid gene index")
    rows=[]; summaries=[]; legacy=[]
    for run in RUNS:
        with np.load(src/(run+".npz"),allow_pickle=False) as data:
            m,ids,labels=data["mask"],data["ids"],data["labels"]
        h,w=m.shape
        if m.shape!=((4414,4433) if run=="full" else (960,960)):raise ValueError("Shape mismatch")
        if not set(labels)<=set(LABELS) or len(ids)!=len(labels) or len(set(ids))!=len(ids) or not np.isin(ids,np.unique(m[m>0])).all():
            raise ValueError("Invalid calls")
        for dx,dy in OFFSETS:
            x,y=(xy+np.array([dx,dy])-(0 if run=="full" else np.array([650,1510]))).T
            ok=(x>=0)&(x<w)&(y>=0)&(y<h)
            for quality,use in [("all",ok),("QV20",ok&q)]:
                # Sparse labels and gaps are preserved through the lookup.
                counts=np.zeros((int(m.max())+1,len(GENES)),dtype=np.int32)
                np.add.at(counts,(m[y[use],x[use]],genes[use]),1)
                counts=counts[ids]
                for mod,panel in MODULES.items():
                    z=counts[:,[GENES.index(g) for g in panel]].sum(axis=1)
                    for lab in LABELS:
                        v=z[labels==lab]
                        if len(v):legacy.append([run,quality,dx,dy,mod,lab,len(v),int((v>0).sum()),int(v.sum())])
            b=(counts[:,:4]>0).sum(axis=1)
            t=(counts[:,4:8]>0).sum(axis=1)
            if dx==dy==0:
                df=pd.DataFrame(counts,columns=GENES)
                df.insert(0,"phenotype",labels)
                df.insert(0,"id",ids)
                df.to_csv(out/f"{run}_QV20.csv",index=False,lineterminator="\n")
            for k in [2,1]:
                state=np.select([(b>=k)&(t==0),(t>=k)&(b==0),(t>0)&(b>0)],[0,1,2],default=3)
                table=np.array([[np.sum((state==j)&(labels==lab)) for lab in LABELS] for j in range(4)])
                if table.sum()!=len(ids):raise ValueError("Incomplete denominator")
                for name,line in zip(STATES,table):
                    rows.append([run,k,dx,dy,name,*line,line.sum()])
                den=table[:2].sum(axis=1)
                rates=np.divide(table[:2,0],den,out=np.full(2,np.nan),where=den>0)
                summaries.append([run,k,dx,dy,len(ids),*den,den.sum()/len(ids),*rates,rates[0]-rates[1]])
    prev=pd.read_csv(HERE/"results/projectRNA/detection.csv")
    if out==src:pd.DataFrame(legacy,columns=prev.columns).to_csv(out/"detection.csv",index=False,lineterminator="\n")
    sort=lambda d:d.sort_values(list(d.columns[:6])).reset_index(drop=True)
    if out!=src:pd.testing.assert_frame_equal(sort(pd.DataFrame(legacy,columns=prev.columns)),sort(prev))
    print(f"Reproduced {len(legacy)} RNA rows including molecule totals.")
    keys=["run","min_genes","dx","dy"]
    pd.DataFrame(rows,columns=keys+["rna",*LABELS,"n"]).to_csv(out/"counts.csv",index=False,lineterminator="\n")
    summary=pd.DataFrame(summaries,columns=keys+["retained","B_only","T_only","fraction_restricted","B_call_in_B","B_call_in_T","difference"])
    summary.to_csv(out/"contrast.csv",index=False,float_format="%.9f",lineterminator="\n")
    print(summary.query("dx==0 and dy==0").to_string(index=False))

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    g=p.add_mutually_exclusive_group(required=True)
    g.add_argument("--check",action="store_true")
    g.add_argument("--build",type=Path,help="core03_tonsil directory")
    for name in RUNS:p.add_argument("--"+name,type=Path,help="completed workflow directory")
    p.add_argument("--output",type=Path,help="new directory for rebuild")
    a=p.parse_args()
    if a.build:
        if not a.output:p.error("--output is required for --build")
        build(a)
    else:
        src=HERE/"results/tonsil"
        with tempfile.TemporaryDirectory() as temp:
            compute(src,Path(temp))
            for f in Path(temp).glob("*.csv"):
                if f.read_bytes()!=(src/f.name).read_bytes():raise ValueError(f.name)
        print("All tonsil tables agree.")
