"""Compare an independently generated tutorial output with the published tables."""
import argparse, hashlib, json
from pathlib import Path
import numpy as np
import pandas as pd
import tifffile as tif

results=Path(__file__).resolve().parent/'results'
ref=results/'validation_primary'

def tables(a,b,keys,cols=None):
    d,e=[pd.read_csv(file).set_index(keys,verify_integrity=True).sort_index() for file in [a,b]]
    if cols is not None:
        d,e=d[cols],e[cols]
    pd.testing.assert_frame_equal(d,e,check_like=True,rtol=1e-8,atol=1e-9,check_dtype=False)
    print(a.name,len(d),'rows agree')

def tissue(work):
    folder=work/'twi-lung/audit'
    tables(folder/'lung.csv',ref/'twi_lung/metrics.csv',['image','stage'])
    tables(folder/'extents.csv',ref/'twi_lung/extents.csv',['image'])
    for sid in pd.read_csv(folder/'extents.csv').image:
        f=f'{sid}_masks.npz'
        with np.load(folder/f) as a,np.load(results/'transfer/lung'/f) as b:
            for k in ('shape','initial','otsu','reference','final'):
                np.testing.assert_array_equal(a[k],b[k])
    print('All tissue and reference maps agree for 32 slides')

def crop(work):
    d=work/'crop/03_benchmark'
    refdir=ref/'core03_crop'
    tables(d/'segmentation_manifest.csv',refdir/'segmentation_manifest.csv',['method','relative_path'],['status','cell_count','mask_pair_status'])
    with (d/'core03_instanseg_cse.json').open() as file:
        scores=json.load(file)
    truth=json.loads((refdir/'cellsegmentationevaluator_instanseg.json').read_text())
    for key in ['QualityScore','FractionOfMatchedCellsAndNuclei']:
        x,y=[s[key] if key in s else s['Matched Cell'][key] for s in (scores,truth)]
        np.testing.assert_allclose(x,y,rtol=1e-6)
    np.testing.assert_array_equal(tif.imread(next((d/'cellsam').glob('*_mask.tiff'))),tif.imread(results.parents[1]/'examples/core03/reference/instances.tiff'))
    print('Seven segmentation counts, CellSAM labels and InstanSeg evaluation agree')

def breast(work):
    d=work/'validation/segmentation'
    refdir=ref/'comet_breast'
    tables(d/'metrics.csv',refdir/'metrics.csv',['relative_path','method'])
    df=pd.read_csv(d/'segmentation_manifest.csv')
    assert len(df)==21 and (df.status=='ok').all()
    with np.load(refdir/'labels.npz') as z:
        for row in df.itertuples():
            np.testing.assert_array_equal(tif.imread(row.mask_path),z['NS'+Path(row.relative_path).stem[-2:]+'_'+row.method])
    final=pd.read_csv(work/'validation/final_cells/segmentation_manifest.csv')
    winner=json.loads((refdir/'selection.json').read_text())['selected_method']
    assert len(final)==3 and (final.method==winner).all() and final.reused.all()
    for row in final.itertuples():
        np.testing.assert_array_equal(tif.imread(row.mask_path),tif.imread(df.loc[(df.method==winner)&(df.relative_path==row.relative_path),'mask_path'].item()))
    cols=[c for c in pd.read_csv(refdir/'cellsegmentationevaluator_instanseg.csv') if c not in ['nucleus_source','relative_path']]
    tables(work/'validation/paired/metrics.csv',refdir/'cellsegmentationevaluator_instanseg.csv',['relative_path'],cols)
    print('21 prediction masks agree. Three masks reused for',winner)

def immune(work):
    d=work/'immunet'
    manifest=pd.read_csv(results/'transfer/audit/prediction_sha256.csv').query("panel=='immunet'")
    assert len(manifest)==216 and not manifest.duplicated(['model','field']).any()
    for row in manifest.itertuples():
        path=d/'immune'/row.model/(row.field+'_support.tif')
        if hashlib.sha256(path.read_bytes()).hexdigest()!=row.sha256:
            raise ValueError(f"{path}: TIFF checksum differs. Check the labels and TIFF metadata.")
    print('216 ImmuNet mask checksums agree')
    fits=pd.read_csv(d/'summary/fits.csv')
    assert len(fits)==392 and fits.status.eq('ok').all()
    for file in (d/'summary').glob('*.csv'):
        pd.testing.assert_frame_equal(pd.read_csv(file),pd.read_csv(ref/'immunet'/file.name),check_dtype=False,rtol=1.e-8,atol=1.e-9)
    for file,keys in [('classification_summary.csv',['model','units','px','matching']),('localization_summary.csv',['model','channel3'])]:
        tables(d/'summary'/file,ref/'immunet'/file,keys)
    for name,key in [('confusion',['model','tile','units','matching','reference','call']),('by_tile',['model','tile','units','px','matching'])]:
        tables(d/'immunet'/f'{name}.csv',results/'transfer/immunet'/f'{name}.csv',key)
    for method in ['cellsam','cpsam']:
        with np.load(d/'immunet'/f'{method}.npz') as a,np.load(results/'transfer/immunet'/f'{method}.npz') as b:
            assert set(a.files)==set(b.files)
            for k in a.files:
                if a[k].dtype.kind=='f':
                    np.testing.assert_allclose(a[k],b[k],rtol=1e-8,atol=1e-8)
                else:
                    np.testing.assert_array_equal(a[k],b[k])
    print('Both ImmuNet object archives agree')

if __name__=='__main__':
    checks={'tissue':tissue,'crop':crop,'breast':breast,'immune':immune}
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('work',type=Path)
    p.add_argument('checks',nargs='+',choices=checks)
    args=p.parse_args()
    for label in args.checks:
        checks[label](args.work)
