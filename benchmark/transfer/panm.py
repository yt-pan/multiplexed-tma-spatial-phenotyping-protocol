"""Read Pan-M Gold directly from the source archive. Supply gold.zip and a fresh output directory."""
import sys,io,zipfile,hashlib
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from digest_stream import digest_stream
import numpy as np,pandas as pd,tifffile as tif
from measure import ROOT,Labels,fit,discrimination,save

def read(name):
    return tif.imread(io.BytesIO(z.read(name))).squeeze()

if __name__=='__main__':
    archive=Path(sys.argv[1])
    out=Path(sys.argv[2]);out.mkdir(parents=True)
    with archive.open('rb') as stream:
        assert digest_stream(stream,'sha256').hexdigest()=='cabad1337f2ff78b7ffc7cf1d841c5928f1176727faaa6cf520e0f0bea5df387'
    z=zipfile.ZipFile(archive)
    assert z.testzip() is None
    tab=pd.read_csv(z.open('gold_standard_labelled/gold_standard_groundtruth.csv'))
    assert len(tab)==1118874 and not tab.isna().any().any()
    inv=[];scores=[];fits=[];conf=[]
    sig=ROOT/'benchmark/shared_three_marker_signature.csv'
    fields=list(pd.read_csv(sig).columns[2:])
    key=['CD45','CD20','ECAD']
    labels=list(pd.read_csv(sig).Cell_type)
    for (ds,fov),g in tab.groupby(['dataset','fov']):
        prefix=f'gold_standard_labelled/{ds}/'
        ident=fov[:12] if ds.startswith('vectra') else fov
        name,=[s for s in z.namelist() if s.startswith(prefix+'masks/'+ident) and s.endswith(('.tif','.tiff'))]
        m=read(name)
        lab=Labels(m)
        channels=[n for n in z.namelist() if n.startswith(prefix+'fovs/'+ident) and n.endswith(('.tif','.tiff'))]
        paths={Path(n).name.split('.ome')[0].split('.tif')[0]:n for n in channels}
        assert len(paths)==len(channels) and g.cell_id.isin(lab.ids).all()
        sub=g.drop_duplicates()
        assert not sub.duplicated(['cell_id','channel']).any()
        ann=sub.pivot(index='cell_id',columns='channel',values='activity').reindex(lab.ids)
        inv.append(dict(dataset=ds,fov=fov,channels=len(channels),labelled_channels=len(ann.columns),
                        n_mask=len(lab.ids),n_csv=g.cell_id.nunique(),rows=len(g),duplicate_extra=len(g)-len(sub),
                        **{f'activity_{c}':(g.activity==c).sum() for c in range(4)}))
        print(ds,ident,len(lab.ids),flush=True)
        for ch in ann:
            y=ann[ch]
            r=dict(dataset=ds,fov=fov,marker=ch,n0=(y==0).sum(),n1=(y==1).sum(),nonbinary=y.isin([2,3]).sum(),missing=y.isna().sum(),present=ch in paths)
            if ch in paths:
                top,mean=lab.signal(read(paths[ch]))
                if ds=='mibi_breast' and ch in key:lab.data[fields[key.index(ch)]]=top
                for name,v in [('top',top),('mean',mean)]:
                    r[name+'_auc'],r[name+'_ap']=discrimination(y,v)
            scores.append(r)
        if ds=='mibi_breast':
            a=ann[key]
            ref=pd.Series('other binary',index=lab.ids)
            for label,values in zip(labels,pd.read_csv(sig)[fields].values):
                ref[a.eq(values,axis=1).all(axis=1)]=label
            ref[~a.isin([0,1]).all(axis=1)]='nonbinary'
            ref[a.isna().any(axis=1)]='no annotation'
            ok=ref.isin(labels)
            for mode in ['raw',1000,10000,100000,1000000,'p99']:
                pred,info=fit(out/'runs'/str(mode)/ident,ident,lab.data[['Y','X',*fields]],sig,mode)
                fits.append(dict(fov=fov,**info,n_unknown=(pred=='Unknown').sum(),restricted=ok.sum(),agree=((pred==ref)&ok).sum(),
                                 restricted_unknown=((pred=='Unknown')&ok).sum(),other_binary=(ref=='other binary').sum(),
                                 nonbinary=(ref=='nonbinary').sum(),missing=(ref=='no annotation').sum()))
                for (a1,b),n in pd.crosstab(ref,pred).stack().items():
                    conf.append(dict(fov=fov,mode=mode,reference=a1,prediction=b,n=n))
    assert len(inv)==15 and len(fits)==18 and len(scores)==267
    for name,rows in [('panm_fields',inv),('panm_scores',scores),('panm_fit',fits),('panm_matrix',conf)]:save(out,name,rows)
    print(pd.DataFrame(scores).groupby('dataset')[['top_auc','mean_auc','top_ap','mean_ap']].mean())
    print(pd.DataFrame(fits).groupby('mode')[['n','n_unknown','restricted','agree']].sum())
