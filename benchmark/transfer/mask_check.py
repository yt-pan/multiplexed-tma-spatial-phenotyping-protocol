"""Compare a newly produced image folder to the archived prediction digests."""
import argparse,hashlib
from pathlib import Path
import pandas as pd,numpy as np,tifffile as tif

def file_digest(path,algorithm):
    digest=hashlib.new(algorithm)
    with path.open('rb') as stream:
        for block in iter(lambda:stream.read(2**20),b''):digest.update(block)
    return digest.hexdigest()

DATA=Path(__file__).resolve().parents[1]/'results'/'transfer'
def validate(root):
    repeat=pd.read_csv(root/'audit'/'repeat_gpu.csv')
    assert len(repeat)==236 and not repeat.duplicated(['panel','model','field']).any()
    assert repeat.groupby(['panel','model']).size().to_dict()=={(p,m):n for p,n in [('aguado',10),('immunet',108)] for m in ['cellsam','cpsam']}
    assert repeat.sha256.str.fullmatch('[0-9a-f]{64}').all() and repeat.repeat_sha256.str.fullmatch('[0-9a-f]{64}').all()
    assert ((repeat.sha256!=repeat.repeat_sha256)|(repeat.different_pixels==0)).all()
    fit=pd.read_csv(root/'immunet'/'fits.csv')
    x=fit.merge(repeat[repeat.panel=='immunet'],left_on=['model','tile'],right_on=['model','field'],validate='many_to_one')
    assert len(x)==392 and (x.mask_sha256==x.sha256).all()
    print('Repeat manifest:',len(repeat),'files,',sum(repeat.sha256==repeat.repeat_sha256),'matching digests,',repeat.different_pixels.sum(),'changed label pixels.')
    return repeat

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('panel',choices=['immunet','aguado'])
    p.add_argument('path',type=Path,help='Parent of cellsam and cpsam prediction directories')
    a=p.parse_args()
    manifest=validate(DATA)
    problems=[]
    for r in manifest[manifest.panel==a.panel].itertuples():
        f=a.path/r.model/(r.field+'_support.tif')
        same=file_digest(f,'sha256')==r.sha256
        if a.panel=='aguado':
            with np.load(DATA/'aguado'/'packed'/(r.field+'.npz')) as z:
                np.testing.assert_array_equal(tif.imread(f)[150:250,150:250],z[r.model])
        if not same:problems.append(str(f))
    if problems:raise ValueError(('Different file digests. Check TIFF metadata and the actual labels.',problems))
    print('All prediction file digests match for',a.panel)
