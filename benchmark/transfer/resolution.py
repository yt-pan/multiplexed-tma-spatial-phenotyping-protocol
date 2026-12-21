"""Scale sensitivity only, using five individually hashed, complete DAPI members."""
import csv,hashlib,sys,io,tarfile,subprocess,os
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from digest_stream import digest_stream
import numpy as np,pandas as pd,tifffile as tif
from acquire import FILES
from tissue import ROOT
PIN=ROOT/'benchmark/results/transfer/audit/qual_members.csv'
def planes(folder):
    _,name,nb,expected=FILES['qual']
    path=folder/name
    with path.open('rb') as f:
        if path.stat().st_size!=nb or digest_stream(f,'md5').hexdigest()!=expected:raise ValueError(path)
    with PIN.open() as f:rows={r['name']:r for r in csv.DictReader(f)}
    want={f'images/COMET0{i}_DAPI.tif' for i in range(2,7)}
    with tarfile.open(path,mode='r|gz',bufsize=2**20) as t:
        for file in t:
            if file.name not in want:continue
            r=rows[file.name]
            if file.size!=int(r['size']):raise ValueError(file.name)
            data=t.extractfile(file).read()
            if hashlib.sha256(data).hexdigest()!=r['sha256']:raise ValueError(file.name)
            a=tif.imread(io.BytesIO(data))
            assert a.ndim==2 and a.dtype=='uint16' and all(v%8==0 for v in a.shape)
            yield Path(file.name).stem.split('_')[0],a
            want.remove(file.name)
            if not want:break
    assert not want

def apply(im,d):
    img=d/'images';img.mkdir(parents=True)
    path=img/'DAPI_Example.tiff'
    tif.imwrite(path,im[None],photometric='minisblack',metadata={'axes':'CYX'})
    assert tif.imread(path).shape==(1,*im.shape)
    with (d/'log.txt').open('w') as log:
        proc=subprocess.run([sys.executable,ROOT/'scripts/step02_tissue_segmentation/scripts/tissue_seg_append_mask.py',
              '--input_dir',img,'--output_dir',d/'out','--qc_dir',d/'qc','--use_all_channels_for_tissue','--standalone_mask_tiff',
              '--tissue_channel_indices','0','--tissue_percentile_low','1','--tissue_percentile_high','99',
              '--tissue_channel_aggregation','rms','--blur_threshold','0.005','--max_tissue_fraction_sauvola','0.85','--n_workers','1'],
              stdout=log,stderr=subprocess.STDOUT,env=dict(os.environ,MPLBACKEND='Agg',OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1'))
    if proc.returncode:raise RuntimeError((d/'log.txt').read_text()[-500:])
    result,=list((d/'qc').glob('*.npz'))
    with np.load(result) as z:
        masks={k:z[k].astype(bool) for k in ['initial','final']}
    assert all(m.shape==im.shape for m in masks.values())
    assert not (masks['final']&~masks['initial']).any()
    return masks

def compute(folder):
    rows=[]
    for file in sorted(folder.glob('COMET*_masks.npz')):
        with np.load(file) as z:
            for k in ['initial','final']:
                grids=[]
                for i in [4,8]:
                    shape=z['shape']//i
                    grids.append(np.unpackbits(z[k+str(i)],count=int(np.prod(shape))).reshape(shape).astype(bool))
                x,y=grids
                full=y.repeat(2,axis=0).repeat(2,axis=1)
                area=x.sum()+full.sum()
                rows.append(dict(image=file.stem.split('_')[0],stage=k,height=z['shape'][0],width=z['shape'][1],fraction4=x.mean(),fraction8=y.mean(),
                                 dice=2*(x&full).sum()/area if area else np.nan))
    assert len(rows)==10
    return pd.DataFrame(rows)

def run(src,dest):
    for name,a in planes(src):
        packed={}
        for i in [4,8]:
            im=np.rint(a.reshape(len(a)//i,i,a.shape[1]//i,i).mean(axis=(1,3))).astype('uint16')
            masks=apply(im,dest/name/str(i))
            packed.update({k+str(i):np.packbits(m) for k,m in masks.items()})
            print(name,i,masks['final'].mean(),flush=True)
        np.savez_compressed(dest/(name+'_masks.npz'),shape=a.shape,**packed)
    frame=compute(dest)
    frame.to_csv(dest/'scale.csv',index=False,lineterminator='\n',float_format='%.10g')
    print(frame.to_string(index=False))
if __name__=='__main__':run(Path(sys.argv[1]),Path(sys.argv[2]))
