"""All released Aguado et al. crops. Source IDs are sparse. Do not substitute the nuclear masks."""
import sys,hashlib,json,urllib.request,time
from pathlib import Path
import numpy as np,pandas as pd,tifffile as tif
from tiles import normalize
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from score import metrics,compare,watershed
INDEX=json.loads(Path(__file__).with_name('aguado.json').read_text())
def load(source):
    for name,digest in INDEX.items():
        p=source/name
        if hashlib.md5(p.read_bytes()).hexdigest()!=digest:raise ValueError(name)
    for n in sorted(k for k in INDEX if '_GT_' not in k):
        a=n[:-4]
        x=tif.imread(source/n)
        assert x.shape==(7,100,100)
        yield a,x
def prepare(source,out):
    source.mkdir(parents=True,exist_ok=True)
    for name,digest in INDEX.items():
        p=source/name
        if p.exists():continue
        url='https://zenodo.org/api/records/22107836/files/'+name+'/content'
        with urllib.request.urlopen(url,timeout=90) as response:data=response.read()
        if hashlib.md5(data).hexdigest()!=digest:raise ValueError(name)
        p.write_bytes(data)
        time.sleep(1)
    folder=out/'fields';folder.mkdir(parents=True)
    for a,x in load(source):
        n=normalize(x[6])
        s=np.max([normalize(plane) for plane in x[:6]],axis=0)
        np.savez(folder/(a+'.npz'),nuclear=np.pad(n,150,'reflect'),support=np.pad(s,150,'reflect'))
def evaluate(source,out):
    scores=[];channel=[]
    for a,x in load(source):
        mask=tif.imread(source/(a+'_GT_cells.tif'))
        nuc=tif.imread(source/(a+'_GT_nuclei.tif'))
        assert mask.shape==nuc.shape==(100,100)
        edge=np.unique(np.r_[mask[0],mask[-1],mask[:,0],mask[:,-1]])
        for c,image in enumerate(x):
            inside=image[nuc>0]
            outside=image[nuc==0]
            from scipy.stats import rankdata
            v=rankdata(np.r_[inside,outside])
            auc=(v[:len(inside)].mean()-(len(inside)+1)/2)/len(outside)
            channel.append(dict(field=a,channel=c,nuclear_pixel_auc=auc,nuclear_pixels=len(inside)))
        fit=out/'packed';fit.mkdir(exist_ok=True)
        pred={k:tif.imread(out/k/(a+'_support.tif'))[150:250,150:250] for k in ['cellsam','cpsam']}
        with np.load(out/'fields'/(a+'.npz')) as z:
            pred['watershed']=watershed(255*z['nuclear'][150:250,150:250],255*z['support'][150:250,150:250])
        np.savez_compressed(fit/(a+'.npz'),ref=mask,nuc=nuc,x=x,**pred)
        for method,p in pred.items():
            s,ids,hit=compare(mask,p)
            border=np.isin(ids,edge)
            scores.append(dict(field=a,method=method,**s,border=border.sum(),border_hits=hit[border].sum()))
    fields=pd.DataFrame(scores)
    assert len(fields)==30
    pooled=fields.groupby('method',as_index=False).sum(numeric_only=True)
    pooled['field']='Pooled'
    table=metrics(pd.concat([fields,pooled],ignore_index=True))
    table.to_csv(out/'instances.csv',index=False,lineterminator='\n',float_format='%.10g')
    pd.DataFrame(channel).to_csv(out/'channels.csv',index=False,lineterminator='\n',float_format='%.10g')
    print(table.tail(3).to_string(index=False))
    print(pd.DataFrame(channel).groupby('channel').nuclear_pixel_auc.mean())
if __name__=='__main__':
    {'prepare':prepare,'score':evaluate}[sys.argv[1]](Path(sys.argv[2])/'aguado',Path(sys.argv[3]))
