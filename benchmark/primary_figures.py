"""Plot the three primary comparisons from compact, reproducible tables."""
from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

root=Path(__file__).resolve().parent/"results/validation_primary"
names={"cellsam":"CellSAM","cellpose_sam":"Cellpose-SAM","cellpose":"Cellpose",
       "mediar":"MEDIAR","stardist":"StarDist","instanseg":"InstanSeg","watershed":"Seeded watershed"}
colors=["#006D77","#335A9C","#BA531F","#774983","#67802A","#A93B61","#607684"]

def bars(table,title,out):
    fig,ax=plt.subplots(figsize=(12,5.6),layout="constrained")
    table.T.plot.bar(ax=ax,width=.83,color=colors,rot=0)
    ax.set_ylim(0,1)
    ax.set_ylabel("Score")
    ax.set_xlabel("")
    ax.set_title(title,loc="left",weight="bold",pad=12)
    ax.legend(ncol=min(len(table),4),loc="upper center",frameon=False,fontsize=9)
    ax.grid(axis="y",alpha=.2)
    ax.set_axisbelow(True)
    ax.spines[["right","top"]].set_visible(False)
    fig.savefig(out,dpi=175)
    plt.close(fig)

def segmentation(out):
    dst=root/"comet_breast"
    cols={"precision":"Precision","recall":"Recall","f1":"Instance F1","mean_iou":"Matched IoU",
          "pq":"Panoptic quality","dice":"Foreground Dice","foreground_iou":"Foreground IoU"}
    x=pd.read_csv(dst/"metrics.csv")
    assert set(x.method)==set(names) and len(x)==21 and not x.duplicated(["relative_path","method"]).any()
    y=x.groupby("method")[list(cols)].mean().sort_values("f1",ascending=False)
    np.testing.assert_allclose(y,pd.read_csv(dst/"method_summary.csv",index_col="method").loc[y.index,list(cols)])
    bars(y.rename(index=names,columns=cols),"COMET breast  |  Mean scores across NS22, NS58 and NS93",out/"segmentation_metrics_by_method.png")
    data=pd.read_csv(root/"core03_crop/method_counts.csv").sort_values("cell_count")
    fig,ax=plt.subplots(figsize=(8.2,3.8),layout="constrained")
    rects=ax.barh(data.method.map(names),data.cell_count,color="#197579",height=.65)
    ax.bar_label(rects,labels=[f"{v:,}" for v in data.cell_count],padding=5)
    ax.set_title("Core03 crop  |  Detected cells before filtering",loc="left",weight="bold")
    ax.set_xlabel("Cell count")
    ax.set_xlim(0,data.cell_count.max()*1.15)
    ax.spines[["right","top","left"]].set_visible(False)
    fig.savefig(out/"core03_step03_method_counts.png",dpi=175)
    plt.close(fig)

def phenotyping(out):
    dst=root/"immunet"
    d=pd.read_csv(dst/"classification_summary.csv")
    d.index=d.model.map({"cellsam":"CellSAM","cpsam":"Cellpose-SAM"})+" · "+d.units
    cols={"macro_F1":"Macro F1","T_F1":"T-cell F1","B_F1":"B-cell F1","correct_fraction":"Correct T/B fraction","negative_call_fraction":"T/B calls at negatives"}
    bars(d[list(cols)].rename(columns=cols),"ImmuNet  |  Five-marker CELESTA classification on 98 CD20 tiles",out/"immunet_classification_summary.png")

if __name__=="__main__":
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output',type=Path,nargs='?',default=Path('../figures'))
    out=parser.parse_args().output
    out.mkdir(exist_ok=True,parents=True)
    segmentation(out)
    phenotyping(out)
