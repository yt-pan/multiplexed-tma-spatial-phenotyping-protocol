"""Export a compact archive of predictions and recompute sparse-point evaluations without network inference."""
from pathlib import Path
import sys,json
import numpy as np,pandas as pd,tifffile as tif
from scipy.optimize import linear_sum_assignment
from scipy.spatial import cKDTree,distance
from tiles import annotations,panel_for
from skimage.filters import threshold_otsu
from measure import Labels,save,discrimination
MODELS=['cellsam','cpsam']
REF=['T cell','B cell','Tumor cell','Other cell','No cell']
CALL=['Unknown','T','B','Fit failure','No match']

def export(source,work,out):
    out.mkdir(parents=True)
    annot=annotations(source,'val')
    meta=pd.read_csv(work/'tiles.csv')
    assert meta.tile.is_unique and len(meta)==108
    points=[];fits=[]
    arrays={m:{} for m in MODELS}
    for t in meta.itertuples():
        a=annot[(t.dataset,t.slide,t.origin)]
        assert len(a)==t.n
        for i,r in enumerate(a):
            if r['type'] not in REF:raise ValueError(r['type'])
            points.append(dict(tile=t.tile,point=i,x=r['x'],y=r['y'],reference=r['type']))
        for m in MODELS:
            if t.panel!=panel_for(t.dataset):raise ValueError(t.tile)
            if t.channel3=='CD56':
                lab=Labels(tif.imread(work/m/(t.tile+'_support.tif')))
                arrays[m][t.tile+'_id']=lab.ids.astype('uint32')
                arrays[m][t.tile+'_xy']=lab.data[['X','Y']].to_numpy()
                continue
            if t.channel3!='CD20':raise ValueError(t.tile)
            folder=work/'fits'/m/t.tile
            fits.extend(json.loads((folder/'meta.json').read_text()))
            with np.load(folder/'objects.npz') as obj:
                for k in obj.files:arrays[m][t.tile+'_'+k]=obj[k]
    meta.to_csv(out/'tiles.csv',index=False,lineterminator='\n')
    save(out,'points',points)
    for m in MODELS:
        for mode in ['raw','p99']:
            group=[r for r in fits if r['model']==m and r['mode']==mode]
            if len(group)!=98 or not any(r['nT']+r['nB'] for r in group):
                raise ValueError(f'{m} {mode}: incomplete fits or no named calls. Check the signature.')
    save(out,'fits',fits)
    for name,kv in arrays.items():np.savez_compressed(out/(name+'.npz'),**kv)

def match(x,y,r):
    """Rows in x get distinct columns of y, or -1, maximizing hits then minimizing distance."""
    idx=np.full(len(x),-1,int)
    if not len(y) or not len(x):return idx
    cand=sorted(set(j for group in cKDTree(y).query_ball_point(x,r+1e-10) for j in group))
    if not cand:return idx
    matrix=distance.cdist(x,y[cand])
    cost=(r+1)*(len(x)+1)
    z=np.c_[np.where(matrix<=r,matrix,2*cost),np.full((len(x),len(x)),cost)]
    i,j=linear_sum_assignment(z)
    ok=j<len(cand)
    idx[i[ok]]=np.asarray(cand)[j[ok]]
    assert len(set(idx[ok]))==ok.sum() and (matrix[i[ok],j[ok]]<=r).all()
    return idx
def nearest(x,y,names,r):
    result=np.full(len(x),4,int)
    keep=np.flatnonzero(np.isin(names,[1,2]))
    if keep.size:
        dis,j=cKDTree(y[keep]).query(x)
        ok=dis<=r
        result[ok]=names[keep[j[ok]]]
    return result
def otsu_calls(cd3,cd20):
    def high(v):return v>threshold_otsu(v) if len(v) and np.ptp(v)>0 else np.zeros(len(v),dtype=bool)
    h,b=high(cd3),high(cd20)
    return np.where(h&~b,1,np.where(b&~h,2,0))

def counts(ref,pred):
    pos=ref<=1
    named=(pred==1)|(pred==2)
    hit=(ref+1==pred)&pos
    return dict(n=len(ref),positive=int(pos.sum()),missed=int((pos&(pred==4)).sum()),unknown=int((pos&(pred==0)).sum()),
                fit_failure=int((pos&(pred==3)).sum()),wrong=int((pos&named&~hit).sum()),correct=int(hit.sum()),
                negative=int((~pos).sum()),negative_called=int((~pos&named).sum()),
                **{k+label:int(total) for k,label,total in [
                    ('ref','T',(ref==0).sum()),('pred','T',(pred==1).sum()),('tp','T',(hit&(ref==0)).sum()),
                    ('ref','B',(ref==1).sum()),('pred','B',(pred==2).sum()),('tp','B',(hit&(ref==1)).sum())]})
def calc(df):
    t=df.copy()
    for label in ['T','B']:
        tp=t['tp'+label];n=t['ref'+label];p=t['pred'+label]
        t[label+'_precision']=tp/p.replace(0,np.nan)
        t[label+'_recall']=tp/n.replace(0,np.nan)
        t[label+'_F1']=2*tp/(n+p).replace(0,np.nan)
    t['macro_F1']=(t.T_F1+t.B_F1)/2
    t['correct_fraction']=t.correct/t.positive.replace(0,np.nan)
    t['negative_call_fraction']=t.negative_called/t.negative.replace(0,np.nan)
    t['named_fraction']=(t.correct+t.wrong)/t.positive.replace(0,np.nan)
    t['conditional_concordance']=t.correct/(t.correct+t.wrong).replace(0,np.nan)
    t['matched_fraction']=1-t.missed/t.positive.replace(0,np.nan)
    return t
def summary(rows,out):
    df=pd.DataFrame(rows)
    cols=list(counts(np.array([0]),np.array([1])))
    assert (df[['missed','unknown','fit_failure','wrong','correct']].sum(axis=1)==df.positive).all()
    groups=['model','units','matching','px']
    for _,g in df.groupby(groups):
        assert len(g)==98 and g.tile.nunique()==98 and g.slide.nunique()==43
        if g.matching.iloc[0]=='unique_xy':assert g.n.sum()==5614
        else:assert (g.n.sum(),g.refT.sum(),g.refB.sum())==(5620,1400,877)
    save(out,'by_tile',calc(df))
    for name,extra in [('by_tissue',['tissue']),('pooled',[])]:
        pooled=df.groupby(groups+extra,as_index=False)[cols].sum()
        save(out,name,calc(pooled))
    intervals=[];deltas=[]
    for (model,rule,r),q in df.groupby(['model','matching','px']):
        samples={}
        for units,g in q.groupby('units'):
            by=g.groupby(['tissue','slide'])[cols].sum()
            rnd=np.random.default_rng(17)
            ids=rnd.integers(len(by),size=(10000,len(by)))
            vals=by.to_numpy()[ids].sum(axis=1)
            stats=calc(pd.DataFrame(vals,columns=cols))
            samples[units]=stats
            for k in ['macro_F1','T_F1','B_F1','T_precision','B_precision','T_recall','B_recall','correct_fraction','negative_call_fraction','named_fraction','matched_fraction']:
                lo,hi=stats[k].quantile([.025,.975])
                intervals.append(dict(model=model,matching=rule,px=r,units=units,slides=len(by),metric=k,lo=lo,hi=hi))
        for k in ['macro_F1','correct_fraction','negative_call_fraction','named_fraction']:
            for baseline in ['raw','otsu']:
                lo,hi=(samples['p99'][k]-samples[baseline][k]).quantile([.025,.975])
                deltas.append(dict(model=model,matching=rule,px=r,metric=k,contrast='p99_minus_'+baseline,lo=lo,hi=hi))
    save(out,'intervals',intervals)
    save(out,'paired_change',deltas)
def analyze(src,out):
    points=pd.read_csv(src/'points.csv')
    meta=pd.read_csv(src/'tiles.csv')
    assert len(points)==6570 and not points.duplicated(['tile','point']).any() and set(meta.tile)==set(points.tile)
    assert points.reference.isin(REF).all()
    assert len(meta)==108 and meta.tile.is_unique
    assert points.reference.value_counts().to_dict()=={'T cell':1642,'B cell':877,'No cell':1510,'Other cell':1090,'Tumor cell':1451}
    assert len(meta.query("channel3=='CD20'"))==98
    assert len(meta.query("channel3=='CD56'"))==10
    rows=[];cm=[];signals=[];pairings=[];localization=[]
    for m in MODELS:
        with np.load(src/(m+'.npz')) as objs:
            for t in meta.itertuples():
                subset=points[points.tile==t.tile]
                ref=pd.Categorical(subset.reference,categories=REF).codes
                a=subset[['x','y']].to_numpy()
                get=lambda k:objs[t.tile+'_'+k]
                b=get('xy');ids=get('id')
                if len(ids)!=len(set(ids)) or len(ids)!=len(b) or not np.isfinite(b).all():raise ValueError(t.tile)
                attr=dict(model=m,tissue=t.dataset.split('-paper-')[-1],slide=t.slide,tile=t.tile)
                assert t.panel==panel_for(t.dataset)
                assert t.channel3==('CD20' if t.panel=='lymphocyte' else 'CD56')
                if t.channel3=='CD20':simple=otsu_calls(get('CD3'),get('CD20'))
                unique=~subset.duplicated(['x','y']).to_numpy()
                for px in [5,7,10]:
                    idx=match(a,b,px)
                    ok=idx>=0
                    if px==7:
                        for i,name in enumerate(REF):
                            localization.append(dict(**attr,channel3=t.channel3,reference=name,n=int((ref==i).sum()),
                                                     matched=int((ok&(ref==i)).sum()),objects=len(ids)))
                        if t.channel3=='CD20':
                            for ch,label in [('CD3',0),('CD20',1)]:
                                target=pd.Series((ref[ok]==label).astype(int))
                                auc,ap=discrimination(target,get(ch)[idx[ok]])
                                signals.append(dict(**attr,marker=ch,n_matched=int(ok.sum()),n_positive=int(target.sum()),auc=auc,ap=ap))
                        for i,j in enumerate(idx):
                            pairings.append(dict(model=m,tile=t.tile,point=i,cell_id=int(ids[j]) if j>=0 else 0,
                                                 distance=np.linalg.norm(a[i]-b[j]) if j>=0 else np.nan))
                    if t.channel3!='CD20':continue
                    for unit in ['raw','p99','otsu']:
                        c=simple if unit=='otsu' else get(unit)
                        assert len(c)==len(ids) and np.isin(c,[0,1,2,3]).all()
                        pred=np.full(len(a),4,int);pred[ok]=c[idx[ok]]
                        rows.append(dict(**attr,units=unit,px=px,matching='one_to_one',**counts(ref,pred)))
                        if px==7:
                            reduced=match(a[unique],b,px)
                            dupefree=np.full(unique.sum(),4,int)
                            found=reduced>=0
                            dupefree[found]=c[reduced[found]]
                            rows.append(dict(**attr,units=unit,px=px,matching='unique_xy',**counts(ref[unique],dupefree)))
                            q=nearest(a,b,c,px)
                            rows.append(dict(**attr,units=unit,px=px,matching='nearest_named',**counts(ref,q)))
                            for rule,labels in [('one_to_one',pred),('nearest_named',q)]:
                                for i,j in np.unique(np.c_[ref,labels],axis=0):
                                    cm.append(dict(**attr,units=unit,matching=rule,reference=REF[i],call=CALL[j],n=int(((ref==i)&(labels==j)).sum())))
    save(out,'localization',localization)
    save(out,'matched_markers',signals);save(out,'pairings',pairings);save(out,'confusion',cm)
    summary(rows,out)

def compact(src, out):
    """Produce the tutorial tables from a completed ImmuNet analysis."""
    import shutil
    out.mkdir(parents=True,exist_ok=True)
    for name in ("fits","intervals","localization","paired_change","pooled","tiles"):
        shutil.copyfile(src/(name+".csv"),out/(name+".csv"))
    pooled=pd.read_csv(src/"pooled.csv")
    d=pooled.query("matching=='one_to_one' and px==7 and units in ['raw','p99']").copy()
    if set(zip(d.model,d.units))!={(m,u) for m in MODELS for u in ("raw","p99")} or len(d)!=4:
        raise ValueError("Missing primary comparison")
    d=d.sort_values(["model","units"],ascending=[True,False])
    counts=pd.read_csv(src/"localization.csv")
    keys=["model","channel3"]
    if not counts.groupby(["model","tile"]).objects.nunique().eq(1).all():
        raise ValueError("Conflicting object counts")
    loc=counts.groupby(keys)[["n","matched"]].sum()
    # Each tile has five reference categories but only one set of segmented cells.
    loc["objects"]=counts.drop_duplicates(["model","tile"]).groupby(keys).objects.sum()
    loc["match_fraction"]=loc.matched/loc.n
    loc=loc.reset_index()
    fits=pd.read_csv(src/"fits.csv")
    tiles=pd.read_csv(src/"tiles.csv")
    result=dict(dataset="ImmuNet validation split",n_tiles=len(tiles),
                fit_rows=len(fits),fit_ok_rows=int(fits.status.eq("ok").sum()),
                classification_rows=len(d),classification=d.to_dict("records"),
                localization=loc.to_dict("records"))
    for name,group in tiles.groupby("channel3"):
        result["n_"+name.lower()+"_tiles"]=len(group)
        result["n_"+name.lower()+"_points"]=int(group.n.sum())
    for name,frame in [("classification_summary",d),("localization_summary",loc)]:
        save(out,name,frame)
    (out/"summary.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")

if __name__=='__main__':
    if sys.argv[1]=='pack':
        export(*[Path(v) for v in sys.argv[2:5]])
        analyze(Path(sys.argv[4]),Path(sys.argv[4]))
    elif sys.argv[1]=='score':analyze(Path(sys.argv[2]),Path(sys.argv[3]))
    elif sys.argv[1]=='compact':compact(Path(sys.argv[2]),Path(sys.argv[3]))
    else:raise ValueError('Choose pack, score or compact')
