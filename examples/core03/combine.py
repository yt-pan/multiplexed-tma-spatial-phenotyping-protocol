"""Stack separate core exports for storage. Never create cross-core neighborhoods."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd

def combine(paths):
    seen=set()
    parts=[]
    for path in paths:
        f=pd.read_csv(path,dtype={k:str for k in ['slide_id','core_id','cell_id','unique_cell_id']})
        keys=['slide_id','core_id','cell_id','unique_cell_id']
        if f.empty or f[keys].isna().any().any():raise ValueError("Missing identifiers")
        for col in keys:
            if (f[col].str.strip()!=f[col]).any() or f[col].eq('').any():raise ValueError("Invalid identifier")
        pair=f[['slide_id','core_id']].drop_duplicates()
        if len(pair)!=1:raise ValueError("One core per export required")
        key=tuple(pair.iloc[0])
        if key in seen:raise ValueError("Repeated slide/core pair")
        seen.add(key)
        if f.cell_id.duplicated().any():raise ValueError("Duplicate local cell ID")
        if not np.isfinite(f[['centroid_x','centroid_y']].to_numpy(float)).all():raise ValueError("Nonfinite position")
        if f['Final cell type'].isna().any():raise ValueError("Missing assignment")
        parts.append(f)
    result=pd.concat(parts,ignore_index=True)
    if result.unique_cell_id.duplicated().any():raise ValueError("Duplicate global cell ID")
    return result

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('output',type=Path)
    p.add_argument('exports',type=Path,nargs='+')
    a=p.parse_args()
    combine(a.exports).to_csv(a.output,index=False,mode='x')
