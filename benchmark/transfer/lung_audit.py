"""Post hoc check of TwI coordinate extents and identical polygon sequences."""
from pathlib import Path
import sys,hashlib,shutil
from collections import Counter
import numpy as np,pandas as pd,tifffile as tif
from lung import geometry,reference

def report(folder,slides,full):
    rows=[];poly={}
    hash_table=pd.read_csv(folder/'lung_files.csv').set_index('file')
    assert len(hash_table)==64 and hash_table.index.is_unique
    for r in slides.itertuples():
        key=str(r.image)
        path=folder/'xml'/(key+'.xml')
        assert hashlib.sha256(path.read_bytes()).hexdigest()==hash_table.at[path.name,'sha256']
        geo=geometry(path)
        h,w=full[key]
        coords=[tuple(map(tuple,x['geometry']['coordinates'][0])) for x in geo['features']]
        poly[key]=Counter(coords)
        x,y=np.concatenate(coords).T
        outside=(x<0)|(x>w)|(y<0)|(y>h)
        rows.append(dict(image=int(key),height=h,width=w,vertices=len(x),rings=len(coords),
                         outside=outside.sum(),excess=max(0,x.max()-w,y.max()-h,-x.min(),-y.min())))
        ref=reference(geo,(h,w),(r.height,r.width))
        with np.load(folder/(key+'_masks.npz')) as a:
            np.testing.assert_array_equal(ref,np.unpackbits(a['reference'],count=ref.size).reshape(ref.shape))
    for row in rows:
        a=str(row['image'])
        shared=[(b,sum((poly[a]&poly[b]).values())) for b in poly if b!=a and (poly[a]&poly[b])]
        row['other_image']=int(shared[0][0]) if shared else 0
        row['identical_rings']=sum(n for b,n in shared)
    return pd.DataFrame(rows).sort_values('image').reset_index(drop=True)

def run(out,src=None):
    if src:
        raw,results=src
        (out/'xml').mkdir(exist_ok=True,parents=True)
        shutil.copyfile(raw/'lung_files.csv',out/'lung_files.csv')
        shutil.copyfile(results/'lung.csv',out/'lung.csv')
    table=pd.read_csv(out/'lung.csv').query("stage=='final'")
    assert len(table)==table.image.nunique()==32
    full={}
    if src:
        for k in table.image.astype(str):
            shutil.copyfile(raw/(k+'.xml'),out/'xml'/(k+'.xml'))
            shutil.copyfile(results/k/'masks.npz',out/(k+'_masks.npz'))
            with tif.TiffFile(raw/(k+'.tif')) as f:full[k]=f.series[0].shape[:2]
    else:
        expected=pd.read_csv(out/'extents.csv')
        full={str(x.image):(x.height,x.width) for x in expected.itertuples()}
    df=report(out,table,full)
    if src:df.to_csv(out/'extents.csv',index=False,lineterminator='\n')
    else:pd.testing.assert_frame_equal(expected,df)
    print(df[(df.outside>0)|(df.identical_rings>0)].to_string(index=False))
    print('All 32 XML digests, rasterizations and polygon audits agree.')

if __name__=='__main__':run(Path(sys.argv[3]),(Path(sys.argv[1]),Path(sys.argv[2])))
