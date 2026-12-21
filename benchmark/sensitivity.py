"""Aggregation, selection and unassigned-object diagnostics on the displayed Core03 crop."""
import argparse,sys,subprocess,os,json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.stats import spearmanr

ROOT=Path(__file__).resolve().parents[1]
EX=ROOT/"examples/core03"
panel=json.loads((EX/"panel.json").read_text())
markers=panel["signature_markers"]
ID="unique_cell_id"
def run(cmd):
    with (out/"run.log").open("a") as f:
        subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT,check=True)
def phenotype(table,tag):
    folder=out/tag
    folder.mkdir()
    table.to_csv(folder/"input.csv",index=False)
    run([sys.executable,ROOT/"scripts/step09_prepare_celesta/scripts/prepare_celesta_input.py","--singlecell_csv",folder/"input.csv",
         "--signature_matrix",EX/"signature.csv","--output_dir",folder])
    run([os.getenv("R_SCRIPT_BIN","Rscript"),ROOT/"scripts/step10_celesta/run_celesta.R",
        "--input_table",folder/"celesta_input.csv","--signature_matrix",folder/"celesta_signature_matrix.csv",
        "--output_dir",folder,"--project_title",tag])
    return pd.read_csv(folder/"celesta_cell_assignments.csv",index_col=0)["Final cell type"]

def diagnostics(table,labels,markers,out):
    x=table.set_index(ID).loc[labels.index]
    if len(x)!=len(table) or not x.index.is_unique: raise ValueError("Unmatched table")
    x=x.assign(phenotype=labels)
    summary=x.groupby("phenotype")[["cell_area",*markers]].median()
    summary["n"]=labels.value_counts()
    summary["percent"]=100*summary.n/len(x)
    summary.to_csv(out/"phenotypes.csv")
    def category(name):
        return name if name in ("Unknown","Unknown cells") else "Named"
    c=labels.map(category)
    xy=x[["centroid_x","centroid_y"]].to_numpy()
    nn=cKDTree(xy).query(xy,k=6)[1]
    neighbors=np.array([r[r!=i][:5] for i,r in enumerate(nn)])
    rows=[]
    for name in c.unique():
        idx=(c==name).to_numpy()
        rows.append(dict(category=name,n=idx.sum(),median_DAPI=x.DAPI[idx].median(),median_area=x.cell_area[idx].median(),
            same_fraction=idx[neighbors[idx]].mean(),random_label_expectation=(idx.sum()-1)/(len(x)-1)))
    pd.DataFrame(rows).to_csv(out/"neighborhoods.csv",index=False)
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("replay",type=Path)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    out=a.output.resolve()
    out.mkdir(parents=True)
    os.environ.update(MPLBACKEND="Agg",R_PROFILE_USER=str(EX/"seed.R"))
    run([sys.executable,ROOT/"scripts/step07_single_cell_features/scripts/extract_single_cell_features.py",
        "--input_dir",a.replay/"05_merged/DUCHINI2026","--output_dir",out/"measure","--n_workers","1",
        "--aggregations","mean,median,top_50_mean","--dye_channels",",".join(panel["measurements"]),"--protein_channels="])
    x=pd.read_csv(out/"measure/singlecell_top_50_mean.csv")
    kept=pd.read_csv(a.replay/"08_qc/filtered_singlecell.csv")
    ids=kept[ID]
    y=pd.read_csv(a.replay/"10_celesta/celesta_cell_assignments.csv",index_col=0)["Final cell type"].reindex(ids)
    if y.isna().any(): raise ValueError("Missing labels")
    diagnostics(kept,y,panel["measurements"],out)
    full=phenotype(x,"unfiltered")
    cohort=x.set_index(ID).copy()
    cohort["preQC"]=full
    cohort["excluded"]=~cohort.index.isin(ids)
    pd.crosstab(cohort.preQC,cohort.excluded).to_csv(out/"selection.csv")
    rows=[]
    for name in ["top_50_mean","mean","median","unfiltered"]:
        t=pd.read_csv(out/("measure/singlecell_"+("top_50_mean" if name=="unfiltered" else name)+".csv")).set_index(ID).loc[ids]
        try:
            pred=full.loc[ids] if name=="unfiltered" else phenotype(t.reset_index(),name).loc[ids]
        except subprocess.CalledProcessError:
            tail=(out/"run.log").read_text()[-1800:]
            if "No fitted mixture with the five fixed initializations" not in tail:
                raise
            rows.append(dict(aggregation=name,n=len(ids),status="mixture failed",changed=np.nan,unknown=np.nan))
            (out/(name+"_matrix.csv")).write_text("status\nmixture failed\n")
            continue
        rows.append(dict(aggregation=name,n=len(ids),status="ok",changed=int((y!=pred).sum()),unknown=int((pred=="Unknown").sum()),
            **{m:spearmanr(t[m],kept[m]).statistic for m in markers}))
        pd.crosstab(y.rename("reference"),pred.rename("alternative")).to_csv(out/(name+"_matrix.csv"))
    pd.DataFrame(rows).to_csv(out/"sensitivity.csv",index=False)
    print(pd.DataFrame(rows).to_string(index=False))

