"""Materialize panel-specific ImmuNet inputs with the complete five-marker panel."""
import csv,gzip,hashlib,io,json,tarfile,sys
from pathlib import Path
import numpy as np
import tifffile as tif
from acquire import FILES

MARKER_INDICES = {'CD3': 1, 'FOXP3': 2, 'CD20': 3, 'CD45RO': 4, 'CD8': 5}
def file_digest(path,algorithm):
    digest=hashlib.new(algorithm)
    with path.open('rb') as stream:
        for block in iter(lambda:stream.read(2**20),b''):digest.update(block)
    return digest.hexdigest()
def panel_for(dataset):
    # Source data/panels.json, jtextor/immunet 142522f3f53daae5aa741e40f6e8e3c776fa9d6f.
    if dataset.endswith('-paper-prostate'):return 'lymphocyte_nk_ro'
    if dataset.split('-paper-')[-1] in ['tonsils','bladder','melanoma','lung-bcell','cytoagars']:return 'lymphocyte'
    raise ValueError('Unsupported dataset '+dataset)

def annotations(source,split):
    path=source/f'annotations_{split}.json.gz'
    if hashlib.md5(path.read_bytes()).hexdigest()!=dict(train='d8511525463f43316ebf4f95b77427f9',val='df0b816d99bfabc4468bf3d7d238628b')[split]:raise ValueError(path)
    data=json.loads(gzip.decompress(path.read_bytes()))
    entries={}
    for ds in data:
        if ds['panel']!=panel_for(ds['ds']):raise ValueError('Unexpected markers for '+ds['ds'])
        for slide in ds['slides']:
            for tile in slide['tiles']:
                key=ds['ds'],slide['slide'],tile['tile']
                if key in entries:raise ValueError(key)
                entries[key]=tile['annotations']
    return entries
def write(path,**arrays):
    tmp=path.with_suffix('.tmp')
    with tmp.open('wb') as stream:np.savez(stream,**arrays)
    tmp.replace(path)
def normalize(x):
    y=x[x>0]
    if not len(y):return np.zeros_like(x)
    return np.clip(x/np.quantile(y,.99),0,1).astype('float32')
def prepare(source,dest,stream):
    dest.mkdir(exist_ok=True,parents=True)
    for folder in ['inputs','signals']: (dest/folder).mkdir(exist_ok=True)
    val=annotations(source,'val')
    train=annotations(source,'train')
    assert not (val.keys() & train.keys())
    slides=set(k[:2] for k in train)
    names={}
    for i,k in enumerate(sorted(val)):
        names['/'.join(('tilecache',*k,'components.tiff'))]=(f't{i:03d}',k)
    assert len(names)==108
    print('Expected tiles',len(names),'slide overlap',len(set(k[:2] for k in val)&slides),flush=True)
    rows=[]
    with tarfile.open(fileobj=stream,mode='r|gz',bufsize=2**20) as archive:
        for f in archive:
            if f.name not in names:continue
            tile,k=names.pop(f.name)
            if not f.isfile() or f.size>200000000:raise ValueError(f.name)
            raw=archive.extractfile(f).read()
            img=tif.imread(io.BytesIO(raw))
            if img.ndim!=3 or img.shape[0]!=8 or img.shape[1:]!=(996,1332):raise ValueError((f.name,img.shape))
            panel=panel_for(k[0])
            ch='CD20' if panel=='lymphocyte' else 'CD56'
            dap=img[0].astype('float32')
            markers={name: img[index].astype('float32') for name,index in MARKER_INDICES.items()}
            other=markers['CD20'] if panel=='lymphocyte' else img[3].astype('float32')
            if not np.isfinite(img).all():raise ValueError(f.name)
            if not all(0<=a['x']<1332 and 0<=a['y']<996 for a in val[k]):raise ValueError(k)
            write(dest/'signals'/(tile+'.npz'),DAPI=dap,**markers)
            support=np.maximum(normalize(markers['CD3']),normalize(other))
            write(dest/'inputs'/(tile+'.npz'),nuclear=normalize(dap),support=support)
            rows.append(dict(tile=tile,dataset=k[0],panel=panel,channel3=ch,slide=k[1],origin=k[2],n=len(val[k]),channels=img.shape[0],
                             train_slide=int(k[:2] in slides),sha256=hashlib.sha256(raw).hexdigest()))
            print('Prepared',len(rows),tile,f.name,flush=True)
    if names:raise ValueError(('Missing tiles',list(names)[:2]))
    with (dest/'tiles.csv').open('w',newline='') as file:
        out=csv.DictWriter(file,fieldnames=list(rows[0]))
        out.writeheader()
        out.writerows(sorted(rows,key=lambda r:r['tile']))
if __name__=='__main__':
    source=Path(sys.argv[1]);dest=Path(sys.argv[2])
    _,fn,size,digest=FILES['immune']
    with (source/fn).open('rb') as f:
        if file_digest(source/fn,'md5')!=digest:raise ValueError(fn)
        f.seek(0)
        prepare(source,dest,f)
