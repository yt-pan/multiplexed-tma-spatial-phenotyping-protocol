"""External phenotype agreement, Schürch et al., Mendeley mpjzbtfgfr.1."""
from pathlib import Path
from digest_stream import digest_stream
import argparse,os,subprocess,hashlib,sys,concurrent.futures
import pandas as pd
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
SHA="416cc3926a7a900ce3b22a33be699535ca35ae85fca4585a8ba5dad6d7f3c677"
URL="https://data.mendeley.com/public-files/datasets/mpjzbtfgfr/files/c24351b3-76d7-444f-9edf-0246356b0c78/file_downloaded"
CLASSES=["B","Leukocyte","Epithelium"]
IMMUNE=["CD68+CD163+ macrophages","granulocytes","CD8+ T cells","CD4+ T cells CD45RO+",
"plasma cells","immune cells","Tregs","CD4+ T cells","CD68+ macrophages","CD11b+CD68+ macrophages",
"CD11b+ monocytes","CD11c+ DCs","NK cells","CD3+ T cells","CD68+ macrophages GzmB+",
"CD4+ T cells GATA3+","CD163+ macrophages"]
LABELS={**dict.fromkeys(IMMUNE,"Leukocyte"),"B cells":"B","tumor cells":"Epithelium"}

def read(src):
    if not src.exists():
        from urllib.request import Request,urlopen
        with urlopen(Request(URL,headers={"Referer":"https://data.mendeley.com/datasets/mpjzbtfgfr/1"}),timeout=180) as f:
            src.write_bytes(f.read())
    with src.open("rb") as f:
        if digest_stream(f,"sha256").hexdigest()!=SHA:raise ValueError("Wrong CRC file")
    cols={"CellID":"cell_id","File Name":"core_id","patients":"patient","X:X":"centroid_x","Y:Y":"centroid_y","ClusterName":"original"}
    for col in pd.read_csv(src,nrows=0):
        if col.split(" - ")[0] in ["CD45","CD20","Cytokeratin"]:cols[col]=col.split(" - ")[0]
    x=pd.read_csv(src,usecols=cols.keys()).rename(columns=cols)
    x["slide_id"]="CRC"
    x["unique_cell_id"]="CRC_"+x.cell_id.astype(str)
    if x.unique_cell_id.duplicated().any() or x.core_id.nunique()!=140 or len(x)!=258385: raise ValueError("Unexpected input")
    return x

def run(group):
    name,x=group
    wr=a.output/name
    wr.mkdir()
    x.drop(columns=["original","patient"]).to_csv(wr/"measurements.csv",index=False)
    print(name,len(x),flush=True)
    with (wr/"run.log").open("w") as f:
        for cmd in [[sys.executable,ROOT/"scripts/step09_prepare_celesta/scripts/prepare_celesta_input.py",
                     "--singlecell_csv",wr/"measurements.csv","--signature_matrix",a.output/"signature.csv","--output_dir",wr],
                    [a.rscript,ROOT/"scripts/step10_celesta/run_celesta.R","--input_table",wr/"celesta_input.csv",
                     "--signature_matrix",wr/"celesta_signature_matrix.csv","--output_dir",wr,"--project_title",name,
                     "--max_iteration","10","--cell_change_threshold","0.01"]]:
            if subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT).returncode:
                print("FAILED",name,flush=True)
                return False
    return True

def evaluate(x):
    parts=[]
    for name,g in x.groupby("core_id"):
        path=a.output/name/"celesta_cell_assignments.csv"
        if not path.exists():
            g=g.assign(prediction="Failed")
        else:
            y=pd.read_csv(path).rename(columns={"cell_id":"unique_cell_id","Final cell type":"prediction"})
            if set(y.unique_cell_id)!=set(g.unique_cell_id):raise ValueError(name)
            g=g.merge(y[["unique_cell_id","prediction"]],on="unique_cell_id",validate="1:1")
        parts.append(g)
    x=pd.concat(parts)
    x["reference"]=x.original.map(LABELS).fillna("Outside")
    pd.crosstab(x.original,x.prediction).to_csv(a.output/"all_labels.csv")
    table=pd.crosstab(x.reference,x.prediction)
    print(table)
    table.to_csv(a.output/"confusion.csv")
    if "Failed" in table:raise SystemExit("Missing core results. See individual logs.")
    if not set(x.prediction).issubset(set(CLASSES+["Unknown"])):raise ValueError("Unexpected class")
    # Share only aggregated patient counts including abstentions and unmapped rows.
    x.groupby(["patient","reference","prediction"]).size().rename("n").reset_index().to_csv(
        a.output/"patient_class_counts.csv",index=False,lineterminator="\n")
    x=x[x.reference!="Outside"].copy()
    x["agree"]=x.reference==x.prediction
    x["assigned"]=x.prediction.isin(CLASSES)
    report=x.groupby("patient").agg(n=("agree","size"),correct=("agree","sum"),called=("assigned","sum"))
    report.to_csv(a.output/"by_patient.csv")
    rng=np.random.default_rng(17)
    z=report.to_numpy()[rng.integers(len(report),size=(10000,len(report)))].sum(axis=1)
    print("Agreement, coverage, conditional agreement, patient bootstrap interval",
          x.agree.mean(),x.assigned.mean(),x.agree.sum()/x.assigned.sum(),np.quantile(z[:,1]/z[:,0],[.025,.975]))
    if "Failed" in table:raise SystemExit("Missing core results. See individual logs.")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("src",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("--rscript",default="Rscript")
    p.add_argument("--jobs",type=int,default=2)
    p.add_argument("--evaluate",action="store_true")
    a=p.parse_args()
    a.output=a.output.resolve()
    os.environ.update(MPLBACKEND="Agg",OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1",
                      R_PROFILE_USER=str(ROOT/"examples/core03/seed.R"))
    x=read(a.src)
    if not a.evaluate:
        a.output.mkdir(parents=True)
        (a.output/"signature.csv").write_text("Cell_type,Lineage_level,CD45,CD20,Cytokeratin\nB,1_0_1,1,1,0\nLeukocyte,1_0_2,1,0,0\nEpithelium,1_0_3,0,0,1\n")
        with concurrent.futures.ThreadPoolExecutor(a.jobs) as pool:
            list(pool.map(run,x.groupby("core_id")))
    evaluate(x)
