"""Re-extract all 16 channels of Core03 without changing the 15-marker fit."""
import argparse,hashlib,sys,json
from pathlib import Path
import numpy as np
import pandas as pd
import tifffile as tif
ROOT=Path(__file__).resolve().parents[1]
SAMPLE=ROOT/'examples/core03'
sys.path.insert(0,str(ROOT/'scripts/step07_single_cell_features/scripts'))
from extract_single_cell_features import per_label_top_stats

def extract(source,out):
    with source.open('rb') as f:
        if hashlib.sha256(f.read()).hexdigest()!=json.loads((SAMPLE/'download.json').read_text())['sha256']:
            raise ValueError("Unrecognized source image")
    out.mkdir(parents=True)
    channels=pd.read_csv(SAMPLE/'source_channels.csv').name.replace({' #945;SMA - TRITC':'αSMA - TRITC'}).tolist()
    for tag in ['crop','swap','full']:
        with np.load(ROOT/f'benchmark/results/tonsil/{tag}.npz') as a:
            m,ids=a['mask'],a['ids']
        pos=np.flatnonzero(m)
        order=pos[np.argsort(m.ravel()[pos],kind='stable')]
        uniq,start,count=np.unique(m.ravel()[order],return_index=True,return_counts=True)
        with tif.TiffFile(source) as f:
            if f.series[0].shape!=(16,4414,4433):raise ValueError("Unexpected image geometry")
            frame=pd.DataFrame(index=uniq)
            for ch,page in zip(channels,f.series[0].pages):
                x=page.asarray()
                if tag!='full':x=x[1510:2470,650:1610]
                frame[ch]=per_label_top_stats(uniq,start,count,x.ravel()[order],.5,'mean')
        frame.loc[ids].rename_axis('cell_id').to_csv(out/f'{tag}.csv',index=True,lineterminator='\n')
        print(tag,len(ids),len(frame.columns),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('source',type=Path)
    p.add_argument('out',type=Path)
    a=p.parse_args()
    extract(a.source,a.out)
