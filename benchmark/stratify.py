"""Exploratory object strata. These overlapping sets are not cell annotations."""
import argparse
import numpy as np
import pandas as pd
from pathlib import Path
from scipy import ndimage as ndi
from scipy.spatial import cKDTree
import tifffile as tif
from score import compact,compare
p=argparse.ArgumentParser(description=__doc__)
p.add_argument("work",type=Path)
w=p.parse_args().work
rows=[]
for field in ["NS22","NS58","NS93"]:
    ref=tif.imread(w/f"he/Lunaphore-Breast Cancer_NS-{field[2:]}_GTLabelImage.tif")
    data=np.load(w/f"fields/{field}.npz")
    ids,r,ra=compact(ref)
    xy=ndi.center_of_mass(np.ones_like(ref),ref,ids)
    distance=cKDTree(xy).query(xy,k=6)[0][:,-1]
    edge=np.isin(ids,np.unique(np.r_[ref[0],ref[-1],ref[:,0],ref[:,-1]]))
    cd,ck=[ndi.mean(data[m],ref,ids) for m in ["CD45","CK"]]
    sets={"CD45 high":cd>=np.quantile(cd,.75),"CD45 low":cd<=np.quantile(cd,.25),
          "CK high":ck>=np.quantile(ck,.75),"both below median":(cd<np.median(cd))&(ck<np.median(ck)),
          "dense":distance<=np.quantile(distance,.25),"frame":edge,"all":np.ones(len(ids),bool)}
    for method in ["sam","cp"]:
        mask=tif.imread(w/f"{method}/{field}_CD45.tif")
        stats,_,hit=compare(ref,mask)
        _,q,pa=compact(mask)
        pairs,inter=np.unique(r*len(pa)+q,return_counts=True)
        i,j=np.divmod(pairs,len(pa))
        ok=(i!=0)&(j!=0)
        part=ok&(10*inter>=ra[i])
        split=np.bincount(i[part],minlength=len(ra))[1:]>=2
        part=ok&(10*inter>=pa[j])
        merged=np.bincount(j[part],minlength=len(pa))>=2
        affected=np.isin(ids,ids[i[part&merged[j]]-1])
        assert sum(split)==stats["split_ref"] and merged.sum()==stats["merged_pred"]
        for group,s in sets.items():
            rows.append([field,method,group,s.sum(),hit[s].sum(),(~hit[s]).sum(),split[s].sum(),affected[s].sum()])
out=pd.DataFrame(rows,columns=["field","model","stratum","n","matched","missed","split","merge_involved"])
out.to_csv(w/"stratified_errors.csv",index=False)
print(out.groupby(["model","stratum"]).sum(numeric_only=True))
