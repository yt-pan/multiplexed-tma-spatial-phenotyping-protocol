"""External cross-modality tissue stress test on TwI lung slides."""
from pathlib import Path
import os,sys,csv,time,subprocess,concurrent.futures,json,hashlib
import tifffile as tif
import numpy as np,pandas as pd
from skimage.filters import threshold_otsu
from xml.etree import ElementTree as et
from tissue import ROOT,reference,score

def file_digest(path,algorithm):
    digest=hashlib.new(algorithm)
    with path.open('rb') as stream:
        for block in iter(lambda:stream.read(2**20),b''):digest.update(block)
    return digest.hexdigest()

def geometry(file):
    features=[]
    for a in et.parse(file).findall('.//Annotation'):
        name=a.get('PartOfGroup')
        assert a.get('Type')=='Polygon' and name in ['hole','tissue'],(file,a.attrib)
        pts=[[float(r.get('X')),float(r.get('Y'))] for r in sorted(a.findall('.//Coordinate'),key=lambda z:int(z.get('Order')))]
        features.append(dict(properties={'classification':{'name':name}},geometry={'type':'Polygon','coordinates':[pts]}))
    return dict(features=features)

def run(job):
    data,dest,p=job
    key=p.stem
    d=dest/key;img=d/'images'
    img.mkdir(parents=True)
    with tif.TiffFile(p) as f:
        levels=f.series[0].levels
        full=levels[0].shape[:2]
        lev=min(range(len(levels)),key=lambda k:abs(max(levels[k].shape[:2])-1500))
        if max(levels[lev].shape[:2])>4096:raise ValueError('Unexpected pyramid')
        rgb=levels[lev].asarray()
    if not (rgb.ndim==3 and rgb.shape[2]==3 and rgb.dtype==np.uint8):raise ValueError((key,rgb.shape))
    inverted=255-rgb
    tif.imwrite(img/'TwI_Example.tiff',inverted.transpose(2,0,1).astype('uint16'),photometric='minisblack',metadata={'axes':'CYX'})
    avg=inverted.mean(axis=2)
    otsu=avg>threshold_otsu(avg)
    with (d/'log.txt').open('w') as log:
        proc=subprocess.run([sys.executable,ROOT/'scripts/step02_tissue_segmentation/scripts/tissue_seg_append_mask.py',
              '--input_dir',img,'--output_dir',d/'out','--qc_dir',d/'qc','--use_all_channels_for_tissue','--standalone_mask_tiff',
              '--tissue_channel_indices','0,1,2','--tissue_percentile_low','1','--tissue_percentile_high','99',
              '--tissue_channel_aggregation','rms','--blur_threshold','0.005','--max_tissue_fraction_sauvola','0.85','--n_workers','1'],
              stdout=log,stderr=subprocess.STDOUT,env=dict(os.environ,MPLBACKEND='Agg',OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1'))
    if proc.returncode:raise RuntimeError((d/'log.txt').read_text()[-500:])
    path,=list((d/'qc').glob('*.npz'))
    with np.load(path) as z:
        masks={k:z[k] for k in ['initial','final']}
    masks['otsu']=otsu
    ref=reference(geometry(p.with_suffix('.xml')),full,avg.shape)
    packed={k:np.packbits(a) for k,a in dict(**masks,reference=ref).items()}
    best=pd.read_csv(d/'qc/tissue_segmentation_summary.csv').best_method.iloc[0]
    np.savez_compressed(d/'masks.npz',**packed,shape=avg.shape)
    rows=[dict(image=key,level=lev,height=avg.shape[0],width=avg.shape[1],best=best,**score(k,ref,m)) for k,m in masks.items()]
    pd.DataFrame(rows).to_csv(d/'scores.csv',index=False,lineterminator='\n',float_format='%.10g')
    print(key,lev,best,rows[1]['dice'],flush=True)

def merge(data,dest):
    with (data/'lung_files.csv').open() as f:files=list(csv.DictReader(f))
    assert len(files)==64
    scores=[]
    for row in files:
        path=data/row['file']
        assert file_digest(path,'sha256')==row['sha256']
        if path.suffix=='.tif':scores.append(pd.read_csv(dest/path.stem/'scores.csv'))
    assert len(scores)==32
    df=pd.concat(scores,ignore_index=True).sort_values(['image','stage'])
    df.to_csv(dest/'lung.csv',index=False,lineterminator='\n',float_format='%.10g')
    print(df.groupby('stage').agg({'dice':['median','min','max'],'sensitivity':'median','specificity':'median','iou':'median'}))
if __name__=='__main__':
    data=Path(sys.argv[1]);dest=Path(sys.argv[2])
    n=int(sys.argv[3]) if len(sys.argv)>3 else 2
    with concurrent.futures.ThreadPoolExecutor(n) as pool:
        pending=[(data,dest,p) for p in sorted(data.glob('*.tif')) if not (dest/p.stem/'scores.csv').exists()]
        list(pool.map(run,pending))
    merge(data,dest)
