"""Sparse instance matching with strict IoU > 0.5 and a seeded baseline."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
import tifffile as tif
from skimage import filters,segmentation,morphology,feature,measure
from scipy import ndimage as ndi

def compact(mask):
    if mask.ndim!=2 or mask.dtype.kind not in 'iu' or mask.min()<0:
        raise ValueError("Expected nonnegative integer YX labels")
    labels,inv,n=np.unique(mask,return_inverse=True,return_counts=True)
    positive=labels>0
    return labels[positive],inv.ravel().astype(np.int64)+int(labels[0]!=0),np.r_[0,n[positive]]

def compare(ref,pred):
    if ref.shape!=pred.shape: raise ValueError("Shape mismatch")
    rid,r,ra=compact(ref)
    pid,p,pa=compact(pred)
    both=(r>0)&(p>0)
    pair,inter=np.unique(r[both]*len(pa)+p[both],return_counts=True)
    i,j=np.divmod(pair,len(pa))
    union=ra[i]+pa[j]-inter
    good=2*inter>union
    hits=i[good]
    if len(np.unique(hits))!=len(hits) or len(np.unique(j[good]))!=len(hits):
        raise ValueError("Ambiguous matching")
    splits=np.bincount(i[inter*10>=ra[i]],minlength=len(ra))>=2
    merges=np.bincount(j[inter*10>=pa[j]],minlength=len(pa))>=2
    stats=dict(nref=len(rid),npred=len(pid),tp=len(hits),fp=len(pid)-len(hits),fn=len(rid)-len(hits),
        iou_sum=(inter[good]/union[good]).sum(),split_ref=splits.sum(),merged_pred=merges.sum(),
        intersection=inter.sum(),area_sum=ra.sum()+pa.sum())
    return stats,rid,np.isin(np.arange(1,len(ra)),hits)

def metrics(d):
    d=d.copy()
    def div(x,y):
        return x/np.where(y>0,y,np.nan)
    d["precision"]=div(d["tp"],d["npred"])
    d["recall"]=div(d["tp"],d["nref"])
    d["f1"]=div(2*d["tp"],d["npred"]+d["nref"])
    d["pq"]=div(2*d["iou_sum"],d["npred"]+d["nref"])
    d["dice"]=div(2*d["intersection"],d["area_sum"])
    d["mean_iou"]=div(d["iou_sum"],d["tp"])
    d["foreground_iou"]=div(d["intersection"],d["area_sum"]-d["intersection"])
    return d

def watershed(dapi,support):
    def scale(v):
        lo,hi=np.percentile(v,[1,99.8])
        return np.clip((v.astype(float)-lo)/max(hi-lo,1e-8),0,1)
    nuc=filters.gaussian(scale(dapi),1.5)
    marker=filters.gaussian(scale(support),1.5)
    binary=morphology.remove_small_objects(nuc>filters.threshold_otsu(nuc),min_size=20)
    peaks=feature.peak_local_max(ndi.distance_transform_edt(binary),min_distance=6,exclude_border=False,labels=binary)
    seeds=np.zeros(nuc.shape,dtype='int32')
    seeds[tuple(peaks.T)]=np.arange(1,len(peaks)+1)
    fg=ndi.distance_transform_edt(~binary)<=4
    return segmentation.watershed(marker-nuc,seeds,mask=fg)

def score(w,mm):
    prefix="mm" if mm else ""
    folder=w/("mm" if mm else "fields")
    rows=[]; strata=[]; variants=[]
    for name in (["MM01","MM02","MM03"] if mm else ["NS22","NS58","NS93"]):
        key=("MIBI-Melanoma_MM-" if mm else "Lunaphore-Breast Cancer_NS-")+name[2:]
        gt=tif.imread(w/"he"/(key+"_GTLabelImage.tif"))
        x=np.load(folder/(name+".npz"))
        masks={"Watershed":watershed(x["nuclear"],x["CD45"]),
               "Cellpose-SAM":tif.imread(w/(prefix+"cp")/(name+"_CD45.tif")),
               "CellSAM":tif.imread(w/(prefix+"sam")/(name+"_CD45.tif"))}
        if not mm:
            # The public comparison uses CD45 as the common surface-marker
            # channel for every method. The remaining method masks were
            # generated from the same two-channel inputs and are distributed
            # under methods_cd45.
            for method in ["Cellpose", "StarDist", "MEDIAR", "InstanSeg"]:
                masks[method]=tif.imread(w/"methods_cd45"/method/(name+".tif"))
            for support in ["CD45","zero","CK","ECAD"]:
                pred=tif.imread(w/"sam"/f"{name}_{support}.tif")
                stats,_,_=compare(gt,pred)
                variants.append(dict(field=name,method="CellSAM",support=support,**stats))
        for method,pred in masks.items():
            stats,ids,hit=compare(gt,pred)
            rows.append(dict(field=name,method=method,**stats))
            if not mm:
                # Exploratory within-field intensity strata. No phenotype labels inferred.
                cd=ndi.mean(x["CD45"],gt,ids)
                ck=ndi.mean(x["CK"],gt,ids)
                for label,subset in {"CD45 high":cd>=np.quantile(cd,.75),"CD45 low":cd<=np.quantile(cd,.25),
                        "CK high":ck>=np.quantile(ck,.75),"both below median":(cd<np.median(cd))&(ck<np.median(ck))}.items():
                    strata.append(dict(field=name,method=method,stratum=label,n=sum(subset),matched=sum(hit&subset)))
    df=pd.DataFrame(rows)
    pooled=df.groupby("method",as_index=False).sum(numeric_only=True).assign(field="Pooled")
    result=metrics(pd.concat([df,pooled],ignore_index=True))
    result.to_csv(w/(prefix+"scores.csv"),index=False)
    print(result[result.field=="Pooled"].round(4).to_string(index=False))
    if variants:
        d=pd.DataFrame(variants)
        total=d.groupby(["method","support"],as_index=False).sum(numeric_only=True).assign(field="Pooled")
        (w/"supplementary").mkdir(exist_ok=True)
        metrics(pd.concat([d,total],ignore_index=True)).to_csv(w/"supplementary/segmentation_marker_variants_scores.csv",index=False)
    if strata:pd.DataFrame(strata).to_csv(w/"strata.csv",index=False)

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work",type=Path)
    parser.add_argument("--melanoma",action="store_true")
    a=parser.parse_args()
    score(a.work,a.melanoma)
