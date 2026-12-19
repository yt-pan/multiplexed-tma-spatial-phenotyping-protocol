"""Acquired fluorescence defocus control, BBBC006 v1, not a tissue annotation.
Site 1 in column 01 of rows a-p. Both planes jointly. z=12,16,20 in focus,
z=08,24 out of focus by the source's 11..23 definition. Use unmodified Step 2.
"""
from pathlib import Path
import io,struct,time,sys,zlib,hashlib,os,re,zipfile,argparse,subprocess
from urllib.request import Request,urlopen
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd
import tifffile as tif

base=Path(__file__).resolve().parents[1]
planes=[8,12,16,20,24]
sites=[c+'01_s1' for c in 'abcdefghijklmnop']

def read_range(url,bounds):
    for i in range(4):
        try:
            with urlopen(Request(url,headers={'Range':'bytes='+bounds,'Accept-Encoding':'identity'}),timeout=65) as r:
                if r.status!=206:raise ValueError("Use full ZIP fallback in the source directory")
                where=r.headers['Content-Range']
                a,b,n=map(int,re.fullmatch(r'bytes (\d+)-(\d+)/(\d+)',where).groups())
                data=r.read()
                if len(data)!=b-a+1 or (not bounds.startswith('-') and bounds!=f'{a}-{b}'):raise ValueError(where)
                return data,a
        except Exception:
            if i==3:raise
            time.sleep(2**i)

def download(z,source,workers):
    name=f'BBBC006_v1_images_z_{z:02}.zip'
    url='https://data.broadinstitute.org/bbbc/BBBC006/'+name
    local=source/name
    if local.exists():
        with zipfile.ZipFile(local) as zp:files=zp.infolist()
        delta=0
    else:
        tail,delta=read_range(url,'-524288')
        with zipfile.ZipFile(io.BytesIO(tail)) as zp:files=zp.infolist()
    def get(pair):
        site,ch=pair
        item,=[f for f in files if f'_{site}_w{ch}' in f.filename and f.filename.endswith('.tif') and '__MACOSX' not in f.filename]
        target=source/f'z{z:02}_{site}_w{ch}.tif'
        if target.exists():data=target.read_bytes()
        elif local.exists():
            with zipfile.ZipFile(local) as zp:data=zp.read(item.filename)
        else:
            start=delta+item.header_offset
            block,_=read_range(url,f'{start}-{start+item.compress_size+511}')
            if block[:4]!=b'PK\x03\x04':raise ValueError("Member header")
            offset=30+sum(struct.unpack_from('<HH',block,26))
            payload=block[offset:offset+item.compress_size]
            data=zlib.decompress(payload,-15) if item.compress_type==8 else payload
        if zlib.crc32(data)!=item.CRC or len(data)!=item.file_size:raise ValueError(item.filename)
        sha=hashlib.sha256(data).hexdigest()
        if not target.exists():target.write_bytes(data)
        return [z,site,ch,name,item.filename,sha]
    with ThreadPoolExecutor(workers) as pool:
        return list(pool.map(get,[(s,c) for s in sites for c in [1,2]]))

def score(pair):
    z,site=pair
    d=work/f'z{z:02}_{site}'
    images=d/'images'
    mask=d/'qc'/f'BBBC_{site}_mask_stages.npz'
    if not mask.exists():
        images.mkdir(parents=True,exist_ok=True)
        x=np.stack([tif.imread(source/f'z{z:02}_{site}_w{c}.tif') for c in [1,2]])
        if x.shape!=(2,520,696) or x.dtype!=np.uint16:raise ValueError((x.shape,x.dtype))
        tif.imwrite(images/f'BBBC_{site}.tiff',x,metadata={'axes':'CYX'},photometric='minisblack')
        with (d/'log.txt').open('w') as log:
            subprocess.run([sys.executable,base/'scripts/step02_tissue_segmentation/scripts/tissue_seg_append_mask.py',
             '--input_dir',images,'--output_dir',d/'out','--qc_dir',d/'qc','--use_all_channels_for_tissue',
             '--tissue_channel_indices','0,1','--tissue_percentile_low','1','--tissue_percentile_high','99',
             '--tissue_channel_aggregation','rms','--blur_threshold','0.005','--max_tissue_fraction_sauvola','0.85',
             '--n_workers','1'],check=True,stdout=log,stderr=subprocess.STDOUT,
              env=dict(os.environ,MPLBACKEND='Agg',OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1'))
    path,=list((d/'qc').glob('*.npz'))
    with np.load(path) as a:
        n=int(a['blur'].size)
        row=[z,site,int(z<11 or z>23),n,int(a['blur'].sum()),float(a['blur'].mean()),int(a['initial'].sum()),int(a['final'].sum())]
    print(site,z,row[4],flush=True)
    return row

def compact_focus(work,dest):
    """Store binary Step 2 outputs in score order. Field images are retrieved separately."""
    rows=[]
    for z in planes:
        for site in sites:
            path,=list((work/f'z{z:02}_{site}'/'qc').glob('*.npz'))
            with np.load(path) as f:
                rows.append(np.stack([np.packbits(f[k].astype(bool)) for k in ['blur','initial','final']]))
    np.savez_compressed(dest/'focus_masks.npz',packed=np.stack(rows),planes=planes,sites=sites)

def auc(df):
    x=df.loc[df.out_of_focus==1,'fraction'].to_numpy()
    y=df.loc[df.out_of_focus==0,'fraction'].to_numpy()
    return float((x[:,None]>y).mean()+.5*(x[:,None]==y).mean())

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('source',type=Path)
    p.add_argument('work',type=Path)
    p.add_argument('--jobs',type=int,default=2)
    a=p.parse_args()
    source=a.source.resolve()
    work=a.work.resolve()
    source.mkdir(parents=True,exist_ok=True)
    work.mkdir(parents=True)
    rows=[]
    for z in planes:
        rows.extend(download(z,source,a.jobs))
        print('Retrieved',z,flush=True)
    src=pd.DataFrame(rows,columns=['z','site','channel','archive','member','sha256'])
    src.to_csv(work/'source.csv',index=False,lineterminator='\n')
    ref=base/'benchmark/results/focus/source.csv'
    if ref.exists():pd.testing.assert_frame_equal(src,pd.read_csv(ref))
    with ThreadPoolExecutor(a.jobs) as pool:
        rows=list(pool.map(score,[(z,s) for z in planes for s in sites]))
    df=pd.DataFrame(rows,columns=['z','site','out_of_focus','pixels','flagged','fraction','initial','final'])
    df.to_csv(work/'focus.csv',index=False,lineterminator='\n')
    compact_focus(work,work)
    print(df.groupby('z').fraction.agg(['min','median','max']))
    print('Descriptive AUROC',auc(df),'mean of within-site concordance',np.mean([auc(g) for _,g in df.groupby('site')]))
