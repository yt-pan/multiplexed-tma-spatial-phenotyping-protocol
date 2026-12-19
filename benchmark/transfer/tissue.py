"""Two human-reviewed TwI examples. They are not COMET specimens."""
from pathlib import Path
import sys,os,json,subprocess
import numpy as np
import tifffile as tif
import pandas as pd
from skimage.draw import polygon2mask
ROOT=Path(__file__).resolve().parents[2]
def reference(geo,full,shape):
    ref=np.zeros(shape,bool)
    holes=np.zeros(shape,bool)
    def ring(points):return polygon2mask(shape,np.asarray(points)[:,::-1]*np.asarray(shape)/full-.5)
    for g in geo['features']:
        name=g['properties']['classification']['name'].lower()
        assert name in ['hole','tissue']
        geom=g['geometry']
        polygons=geom['coordinates']
        if geom['type']=='Polygon':polygons=[polygons]
        else:assert geom['type']=='MultiPolygon'
        for rings in polygons:
            part=ring(rings[0])
            for r in rings[1:]:part &= ~ring(r)
            if name=='hole':holes |= part
            else:ref |= part
    ref &= ~holes
    assert ref.any() and not ref.all()
    return ref
def score(key,tissue,pred):
    tp=(tissue&pred).sum();fp=(~tissue&pred).sum();fn=(tissue&~pred).sum();tn=(~tissue&~pred).sum()
    return dict(stage=key,tp=tp,fp=fp,fn=fn,tn=tn,dice=2*tp/(2*tp+fp+fn),iou=tp/(tp+fp+fn),sensitivity=tp/(tp+fn),specificity=tn/(tn+fp))
def run(data,dest):
    output=[]
    for key,level in [('hhg',0),('3756068',4)]:
        with tif.TiffFile(data/(key+'.tif')) as f:
            full=f.series[0].shape[:2]
            rgb=f.series[0].levels[level].asarray()
        assert rgb.ndim==3 and rgb.shape[2]==3 and rgb.dtype==np.uint8
        if key=='3756068':rgb=255-rgb
        d=dest/key;img=d/'images'
        img.mkdir(parents=True)
        tif.imwrite(img/'TwI_Example.tiff',rgb.transpose(2,0,1).astype('uint16'),photometric='minisblack',metadata={'axes':'CYX'})
        ref=reference(json.loads((data/(key+'.geojson')).read_bytes()),full,rgb.shape[:2])
        arrays={'reference':np.packbits(ref)}
        with (d/'log.txt').open('w') as log:
            proc=subprocess.run([sys.executable,ROOT/'scripts/step02_tissue_segmentation/scripts/tissue_seg_append_mask.py',
                 '--input_dir',img,'--output_dir',d/'out','--qc_dir',d/'qc','--use_all_channels_for_tissue',
                 '--tissue_channel_indices','0,1,2','--tissue_percentile_low','1','--tissue_percentile_high','99','--tissue_channel_aggregation','rms',
                 '--blur_threshold','0.005','--max_tissue_fraction_sauvola','0.85','--n_workers','1'],stdout=log,stderr=subprocess.STDOUT,env=dict(os.environ,MPLBACKEND='Agg'))
        if proc.returncode:raise RuntimeError((d/'log.txt').read_text()[-800:])
        path,=list((d/'qc').glob('*.npz'))
        with np.load(path) as z:
            for name in ['initial','final']:
                p=z[name]
                assert p.shape==ref.shape
                arrays[name]=np.packbits(p)
                output.append(dict(image=key,level=level,height=p.shape[0],width=p.shape[1],**score(name,ref,p)))
        np.savez_compressed(dest/(key+'_masks.npz'),**arrays,shape=ref.shape)
        print(output[-1],flush=True)
    pd.DataFrame(output).to_csv(dest/'twi.csv',index=False,lineterminator='\n',float_format='%.10g')
if __name__=='__main__':run(Path(sys.argv[1]),Path(sys.argv[2]))
