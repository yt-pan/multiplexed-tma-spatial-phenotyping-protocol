"""Repeat CELESTA fits using bundled object measurements. Input images and point labels are not read."""
import sys,json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np,pandas as pd
from immune_fit import HERE,CALLS,MARKERS,SIGNATURE,fit

def work(task):
    src,out,model,tile=task
    with np.load(src/(model+'.npz')) as a:
        get=lambda k:a[tile+'_'+k]
        X=get('xy')
        x=pd.DataFrame(dict(Y=X[:,1],X=X[:,0],**{m:get(m) for m in MARKERS}),index=get('id'))
        for mode in ['raw','p99']:
            calls,status=fit(out/model/tile/mode,tile,x,SIGNATURE,mode)
            np.testing.assert_array_equal(pd.Categorical(calls,categories=CALLS).codes,get(mode))
            if status["status"]=="ok":
                path=out/model/tile/mode/"celesta_cell_assignments.csv"
                y=pd.read_csv(path,index_col=0)["Final cell type"].loc[[f"{tile}_{i}" for i in x.index]]
                levels=["Unknown",*pd.read_csv(SIGNATURE).Cell_type]
                np.testing.assert_array_equal(pd.Categorical(y,categories=levels).codes,get(mode+"_subtype"))
    print(model,tile,'both fits agree',flush=True)
if __name__=='__main__':
    src=Path(sys.argv[1]);out=Path(sys.argv[2])
    tiles=pd.read_csv(src/'tiles.csv').query("channel3=='CD20'").tile
    assert len(tiles)==98 and tiles.is_unique
    with ThreadPoolExecutor(int(sys.argv[3]) if len(sys.argv)>3 else 2) as pool:
        list(pool.map(work,[(src,out,m,t) for m in ['cellsam','cpsam'] for t in tiles]))
