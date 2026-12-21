"""Fit each ImmuNet tile using all five phenotype markers."""
from pathlib import Path
import os,sys,hashlib,concurrent.futures,json
import numpy as np,pandas as pd,tifffile as tif
from measure import Labels,fit
HERE=Path(__file__).resolve().parent
CALLS=['Unknown','T','B','Fit failure']
MARKERS=['CD3','FOXP3','CD20','CD45RO','CD8']
SIGNATURE=HERE/'immunet_signature.csv'
def tile_fit(item):
    work,kind,tile=item
    folder=work/'fits'/kind/tile
    path=work/kind/f'{tile}_support.tif'
    folder.mkdir(parents=True,exist_ok=False)
    m=tif.imread(path)
    assert m.shape==(996,1332)
    lab=Labels(m)
    with np.load(work/'signals'/f'{tile}.npz') as z:
        for channel in ['DAPI',*MARKERS]:
            lab.data[channel]=lab.signal(z[channel])[0]
    arrays={'id':lab.ids.astype('uint32'),'xy':lab.data[['X','Y']].to_numpy(),
            'area':lab.count.astype('uint32')}
    arrays.update({channel:lab.data[channel].values for channel in ['DAPI',*MARKERS]})
    records=[]
    for mode in ['raw','p99']:
        pred,info=fit(folder/mode,tile,lab.data[['Y','X',*MARKERS]],SIGNATURE,mode)
        if info['status']=='ok':
            calls=pd.read_csv(folder/mode/'celesta_cell_assignments.csv',index_col=0)['Final cell type']
            calls=calls.loc[[f'{tile}_{i}' for i in lab.ids]]
            levels=['Unknown',*pd.read_csv(SIGNATURE).Cell_type.tolist()]
            arrays[mode+'_subtype']=pd.Categorical(calls,categories=levels).codes
            if (arrays[mode+'_subtype']<0).any():raise ValueError('Unrecognized subtype')
        arrays[mode]=pd.Categorical(pred,categories=CALLS).codes
        if (arrays[mode]<0).any():raise ValueError('Unrecognized call')
        records.append(dict(tile=tile,model=kind,**info,mask_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                            nT=int((pred=='T').sum()),nB=int((pred=='B').sum()),nUnknown=int((pred=='Unknown').sum())))
    np.savez_compressed(folder/'objects.npz',**arrays)
    (folder/'meta.json').write_text(json.dumps(records))
    print(kind,tile,len(lab.ids),[r['status'] for r in records],flush=True)
def run(work,n):
    tiles=pd.read_csv(work/'tiles.csv').query("channel3=='CD20'").tile.tolist()
    assert len(set(tiles))==len(tiles)==98
    for model in ('cellsam','cpsam'):
        for tile in tiles:
            path=work/model/f'{tile}_support.tif'
            if not path.is_file():raise FileNotFoundError(path)
    with concurrent.futures.ThreadPoolExecutor(n) as pool:
        list(pool.map(tile_fit,[(work,kind,tile) for kind in ['cpsam','cellsam'] for tile in tiles]))
if __name__=='__main__':run(Path(sys.argv[1]),int(sys.argv[2]) if len(sys.argv)>2 else 2)
