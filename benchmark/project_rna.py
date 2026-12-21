"""Exploratory transcript support on frozen Core03 instance labels. No CELESTA refit."""
from pathlib import Path
from digest_stream import digest_stream
import argparse,hashlib,json
import pandas as pd
import numpy as np
from scipy.spatial import cKDTree
import tifffile as t
from rna import MODULES

def projection(source):
    files={"xenium/cell_boundaries.parquet":"efe171a53af8057435bfcc4069cdb0d7262fdf4a8e070cf36e3252f45ba9e310",
           "xenium/cell_boundaries_comet_space.geojson":"33740525c60a44055c4ff106c47c0e9eb0f3d1b7588ef408d15cf2b01168c6fd",
           "comet/matrix_comet.csv":"640fb2467061bbb21fcec0d51e3e732f15eba6dbea69f7ca9d4b71849b14af0a",
           "comet/keypoints_comet.csv":"ae6d1e59cd26553f7e1c95534cfd0d9df89cc4539288f271e79fcbfd411347ae"}
    for name,sha in files.items():
        with (source/name).open("rb") as f:
            if digest_stream(f,"sha256").hexdigest()!=sha:raise ValueError(name)
    M=np.linalg.inv(np.loadtxt(source/"comet/matrix_comet.csv",delimiter=","))
    def project(xy):
        return xy@M[:2,:2].T+M[:2,2]
    k=pd.read_csv(source/"comet/keypoints_comet.csv")
    err=np.linalg.norm(project(k[["fixedX","fixedY"]].to_numpy())-k[["alignmentX","alignmentY"]].to_numpy(),axis=1)
    b=pd.read_parquet(source/"xenium/cell_boundaries.parquet")
    pts=project(b[["vertex_x","vertex_y"]].to_numpy(dtype=float)/.2125)
    lut={str(key):pts[ii] for key,ii in b.groupby("cell_id").indices.items()}
    # COMET polygons are simplified. Check distance to the nearest original
    # vertex of the same object, independently of its order in the source.
    gaps=[]
    for feat in json.loads((source/"xenium/cell_boundaries_comet_space.geojson").read_text())["features"]:
        key=feat["properties"]["cell_id"]
        poly=feat["geometry"]
        if poly["type"]!="Polygon":continue
        ring=np.asarray(poly["coordinates"][0])[:,:2]
        gaps.append(cKDTree(lut[key]).query(ring)[0].max())
    record=dict(keypoints=len(err),keypoint_median_px=float(np.median(err)),keypoint_max_px=float(err.max()),
                matched_polygons=len(gaps),median_max_vertex_discrepancy=float(np.median(gaps)),p99_max_vertex_discrepancy=float(np.quantile(gaps,.99)))
    print(record,flush=True)
    if len(gaps)<25000 or np.median(gaps)>.1:raise ValueError("Cannot verify projection")
    return project,record

def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("core",type=Path,help="UnumLocalia/core03_tonsil folder")
    cli.add_argument("output",type=Path)
    cli.add_argument("--crop",type=Path,required=True,help="Completed crop replay folder")
    cli.add_argument("--full",type=Path,help="Completed full replay folder")
    cli.add_argument("--swap",type=Path,help="Completed Cellpose-SAM propagation folder")
    a=cli.parse_args()
    project,report=projection(a.core)
    path=a.core/"xenium/transcripts.parquet"
    with path.open("rb") as f:report["transcript_sha256"]=digest_stream(f,"sha256").hexdigest()
    if report["transcript_sha256"]!="64352602942778998d3ea850ac10eb8595ef8b12dc059ffd99dc7ced8e7e99a2":raise ValueError("Unexpected transcript file")
    tx=pd.read_parquet(path,columns=["feature_name","qv","x_location","y_location"])
    report["input_transcripts"]=len(tx)
    tx=tx[tx.feature_name.isin(sum(MODULES.values(),[]))].copy()
    counts=tx.feature_name.value_counts()
    if not all(counts.get(g,0)>0 for g in sum(MODULES.values(),[])):raise ValueError(counts)
    report["genes"]={g:int(counts[g]) for g in sum(MODULES.values(),[])}
    xy=project(tx[["x_location","y_location"]].to_numpy(dtype=float)/.2125)
    if not np.isfinite(xy).all() or tx.qv.isna().any():raise ValueError("Incomplete coordinates or transcript quality")
    x,y=np.floor(xy).astype(int).T
    rows=[]
    for name,run in [("crop",a.crop),("full",a.full),("swap",a.swap)]:
        if not run:continue
        paths=list((run/("masks" if name=="swap" else "04_cells/cellsam")).rglob("*_mask.tiff"))
        if len(paths)!=1:raise ValueError(paths)
        m=t.imread(paths[0])
        h,w=m.shape
        left,top=(0,0) if name=="full" else (650,1510)
        if (h,w)!=((4414,4433) if name=="full" else (960,960)):raise ValueError("Shape mismatch")
        c=pd.read_csv(run/"10_celesta/celesta_cell_assignments.csv")
        ids=c.cell_id.str.rsplit("_",n=1).str[-1].astype(int).to_numpy()
        if len(np.unique(ids))!=len(ids) or not np.isin(ids,np.unique(m[m>0])).all():raise ValueError("Invalid IDs")
        for quality in ["QV20","all"]:
            for dx,dy in [(0,0),(-50,0),(50,0),(0,-50),(0,50)]:
                xx=x-left+dx
                yy=y-top+dy
                ok=(xx>=0)&(xx<w)&(yy>=0)&(yy<h)
                if quality=="QV20":ok&=tx.qv.to_numpy()>=20
                for module,genes in MODULES.items():
                    use=ok&tx.feature_name.isin(genes).to_numpy()
                    z=np.bincount(m[yy[use],xx[use]],minlength=int(m.max())+1)[ids]
                    for label,idx in c.groupby("Final cell type").indices.items():
                        rows.append([name,quality,dx,dy,module,label,len(idx),int((z[idx]>0).sum()),int(z[idx].sum())])
    a.output.mkdir(parents=True)
    (a.output/"projection.json").write_text(json.dumps(report,indent=2))
    df=pd.DataFrame(rows,columns=["run","quality","dx","dy","module","phenotype","n","positive","transcripts"])
    df.to_csv(a.output/"detection.csv",index=False)
    primary=df.query('quality=="QV20" and dx==0 and dy==0')
    print(primary.pivot(index=["run","phenotype","n"],columns="module",values="positive").to_string())
if __name__=="__main__":main()
