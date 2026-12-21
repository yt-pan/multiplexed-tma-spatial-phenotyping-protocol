"""Recompute extended audit tables from the archived runs. No checkpoint needed."""
import argparse,sys,tempfile
from pathlib import Path
import pandas as pd
import numpy as np
import tifffile
from scipy.spatial import cKDTree
from refit import LABELS,RUNS,summarize
from focus import auc
from rna import MODULES
from score import compact,compare
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'scripts/step04_segmentation_benchmark/scripts'))
from segmentation_benchmark_qc import instance_geometry
R=ROOT/'benchmark/results'
E=ROOT/'examples/core03'
FLAGS=['multi','outside_largest_10pct','centroid_out','centroid_other']
DISPLAY=LABELS
def write(out,name,data):
    pd.DataFrame(data).to_csv(out/f'{name}.csv',index=False,lineterminator='\n',float_format='%.9f')

def geom_row(run,d):
    return dict(run=run,n=len(d),**{k:int(d[k].sum()) for k in FLAGS},
        multi_and_out=int((d.multi&d.centroid_out).sum()),max_components=d.components.max())

def neighbors(x):
    # Stable tie-breaking by integer ID, including when centroids coincide.
    xy=x[['centroid_x','centroid_y']].to_numpy()
    ids=x.index.to_numpy()
    tree=cKDTree(xy)
    radius=tree.query(xy,k=6)[0][:,-1]
    allidx=tree.query_ball_point(xy,radius+1e-8)
    return np.array([sorted((j for j in group if j!=i),
        key=lambda j:(((xy[j]-xy[i])**2).sum(),ids[j]))[:5] for i,group in enumerate(allidx)])

def paired(maps,frames,out):
    r,s=maps['crop'],maps['swap']
    ri,u,ra=compact(r);si,v,sa=compact(s)
    both=(u>0)&(v>0)
    ij,c=np.unique(u[both]*len(sa)+v[both],return_counts=True)
    i,j=np.divmod(ij,len(sa))
    valid=2*c>ra[i]+sa[j]-c
    a,b=ri[i[valid]-1],si[j[valid]-1]
    x,y=frames['crop'],frames['swap']
    keep=np.isin(a,x.index)&np.isin(b,y.index)
    a,b=a[keep],b[keep]
    if len(a)!=pd.read_json(R/"swap/agreement.json",typ="series").both_retained or len(set(a))!=len(a) or len(set(b))!=len(b):raise ValueError("Pair count")
    ab=dict(zip(a,b))
    left,right=x.loc[a],y.loc[b]
    shift=np.linalg.norm(left[['centroid_x','centroid_y']].to_numpy()-right[['centroid_x','centroid_y']].to_numpy(),axis=1)*.28
    z=pd.DataFrame(dict(cellsam=a,cpsam=b,delta_um=shift,same_call=left.phenotype.to_numpy()==right.phenotype.to_numpy(),
        area_ratio=right.area.to_numpy()/left.area.to_numpy(),flag_left=left.multi.to_numpy(),flag_right=right.multi.to_numpy()))
    if z.same_call.sum()!=pd.read_json(R/"swap/agreement.json",typ="series").same:raise ValueError("Assignment comparison")
    for tag,l,r in [('paired',left,right),('all',x,y)]:
        nn1=dict(zip(l.index,l.index.to_numpy()[neighbors(l)]))
        nn2=dict(zip(r.index,r.index.to_numpy()[neighbors(r)]))
        z[tag+'_common']=[len({ab.get(k) for k in nn1[i]}&set(nn2[j])) for i,j in ab.items()]
        z[tag+'_jaccard']=z[tag+'_common']/(10-z[tag+'_common'])
    write(out,'pairs',z)
    summary=[]
    for name,sub in [('all',z),('either_multi',z[z.flag_left|z.flag_right]),('neither_multi',z[~(z.flag_left|z.flag_right)])]:
        summary.append(dict(group=name,n=len(sub),median_um=sub.delta_um.median(),p90_um=sub.delta_um.quantile(.9),
            same_call=sub.same_call.mean(),median_area_ratio=sub.area_ratio.median(),
            paired_mean_shared=sub.paired_common.mean(),all_mean_shared=sub.all_common.mean(),
            paired_jaccard=sub.paired_jaccard.mean(),all_jaccard=sub.all_jaccard.mean(),
            paired_all5=(sub.paired_common==5).sum(),all_all5=(sub.all_common==5).sum()))
    write(out,'pair_summary',summary)

def tissue_models(out,geometry):
    rows=[]
    for tag in ['NS22','NS58','NS93']:
        ref=tifffile.imread(R/f'he/Lunaphore-Breast Cancer_NS-{tag[2:]}_GTLabelImage.tif')
        g=instance_geometry(ref)
        geometry.append(geom_row('reference/'+tag,g))
        ids=g.cell_id.to_numpy()
        with np.load(R/f'fields/{tag}.npz') as d:
            cd,ck=[np.bincount(ref.ravel(),weights=d[ch].ravel())[ids]/g.area.to_numpy() for ch in ['CD45','CK']]
        dens=cKDTree(g[['centroid_y','centroid_x']]).query(g[['centroid_y','centroid_x']],k=6)[0][:,-1]
        edge=np.isin(ids,np.unique(np.r_[ref[0],ref[-1],ref[:,0],ref[:,-1]]))
        subsets={'CD45 high':cd>=np.quantile(cd,.75),'CD45 low':cd<=np.quantile(cd,.25),'CK high':ck>=np.quantile(ck,.75),
                 'both below median':(cd<np.median(cd))&(ck<np.median(ck)),'dense':dens<=np.quantile(dens,.25),'frame':edge,'all':np.ones(len(g),bool)}
        for model,ch in [('sam','CD45'),('sam','zero'),('sam','CK'),('sam','ECAD'),('cp','CD45')]:
            pred=tifffile.imread(R/model/f'{tag}_{ch}.tif')
            geometry.append(geom_row(model+'_'+ch+'/'+tag,instance_geometry(pred)))
            stats,rid,hit=compare(ref,pred)
            np.testing.assert_array_equal(rid,ids)
            for name,idx in subsets.items():
                rows.append(dict(field=tag,model=model,support=ch,stratum=name,n=int(idx.sum()),matched=int(hit[idx].sum())))
    a=pd.DataFrame(rows)
    pooled=a.groupby(['model','support','stratum'],as_index=False)[['n','matched']].sum()
    pooled['field']='Pooled'
    a=pd.concat([a,pooled],ignore_index=True)
    a['recall']=a.matched/a.n
    write(out,'channel_recall',a)

def cells(out):
    frames={};maps={};geo=[];groups=[];markers=[];rna=[];profile=[];strata=[];sens=[]
    source=pd.read_csv(E/'source_channels.csv').name.replace({' #945;SMA - TRITC':'αSMA - TRITC'}).tolist()
    for run in RUNS:
        with np.load(R/f'tonsil/{run}.npz') as a:
            m=a['mask'];ids=a['ids'];lab=a['labels']
        maps[run]=m
        g=instance_geometry(m).set_index('cell_id').loc[ids]
        g['phenotype']=lab
        frames[run]=g
        geo.append(geom_row(run,g))
        tx=pd.read_csv(R/f'tonsil/{run}_QV20.csv',index_col='id').loc[ids]
        np.testing.assert_array_equal(tx.phenotype,lab)
        signals=pd.read_csv(R/f'panel16/{run}.csv',index_col=0).loc[ids]
        if list(signals)!=source or not np.isfinite(signals.to_numpy()).all():raise ValueError('Panel')
        inputs=pd.read_csv(R/f'refit/inputs/{run}_input.csv',index_col=0)
        inputs.index=inputs.index.str.rsplit('_',n=1).str[-1].astype(int)
        inputs=inputs.loc[ids]
        np.testing.assert_allclose(inputs[['X','Y']],g[['centroid_x','centroid_y']],rtol=0,atol=1e-8)
        np.testing.assert_allclose(inputs.iloc[:,2:],signals[inputs.columns[2:]],rtol=0,atol=1e-8)
        with np.load(R/f'refit/{run}_refits.npz') as refits:
            ref_ids=[int(s.rsplit('_',1)[1]) for s in refits['ids']]
            predicted=pd.DataFrame(refits['calls'].T,index=ref_ids).loc[ids].values
            np.testing.assert_array_equal(np.array(LABELS)[predicted[:,0]],lab)
            g['flip_count']=(predicted[:,1:]!=predicted[:,:1]).sum(axis=1)
        g['DAPI']=signals.DAPI
        unknown=lab=='Unknown'
        nn=neighbors(g)
        g['unknown_neighbors']=unknown[nn].sum(axis=1)
        g['unknown']=unknown
        b=(tx[['CD22','CD79B','BLK','BANK1']]>0).sum(axis=1)
        t=(tx[['CD2','CD3E','CD3G','CD8A']]>0).sum(axis=1)
        useB=(b>=2)&(t==0);useT=(t>=2)&(b==0)
        for flag in ['none',*FLAGS[:3]]:
            use=np.ones(len(g),bool) if flag=='none' else ~g[flag].to_numpy()
            pr=lab==LABELS[0]
            sens.append(dict(run=run,exclude=flag,n=use.sum(),B_only=(use&useB).sum(),T_only=(use&useT).sum(),
                B_calls_in_B=pr[use&useB].sum(),B_calls_in_T=pr[use&useT].sum(),gap_pp=100*(pr[use&useB].mean()-pr[use&useT].mean())))
        for i,name in enumerate(LABELS):
            use=lab==name
            group=DISPLAY[i]
            v=g.loc[use]
            groups.append(dict(run=run,group=group,**{k:int(v[k].sum()) for k in FLAGS},n=len(v)))
            for j,ch in enumerate(source):
                z=signals.loc[use,ch]
                markers.append(dict(run=run,group=group,index=j,marker=ch,n=len(z),zero=(z==0).sum(),
                       q25=z.quantile(.25),median=z.median(),q75=z.quantile(.75)))
            for key,genes in MODULES.items():
                z=tx.loc[use,genes].sum(axis=1)
                rna.append(dict(run=run,group=group,module=key,n=len(z),detected=(z>0).sum(),fraction=(z>0).mean(),molecules=z.sum()))
        for label,use in [('Unknown',unknown),('Named',~unknown)]:
            v=g.loc[use]
            profile.append(dict(run=run,group=label,n=len(v),fraction=len(v)/len(g),DAPI=v.DAPI.median(),area_um2=v.area.median()*.28**2,
                 mean_unknown_neighbor_fraction=v.unknown_neighbors.mean()/5,random_expected=(unknown.sum()-(label=='Unknown'))/(len(g)-1),
                 mean_fraction_refit_changes=v.flip_count.mean()/20))
        for key in ['DAPI','area']:
            q=pd.qcut(g[key],4,labels=False,duplicates='drop')
            for n,v in g.groupby(q):
                strata.append(dict(run=run,variable=key,bin=str(n+1),lo=v[key].min(),hi=v[key].max(),n=len(v),unknown=v.unknown.sum(),rate=v.unknown.mean()))
        grid=(g.centroid_y*4//m.shape[0]).astype(int).astype(str)+','+(g.centroid_x*4//m.shape[1]).astype(int).astype(str)
        for loc,v in g.groupby(grid):
            strata.append(dict(run=run,variable='grid_yx',bin=loc,lo=np.nan,hi=np.nan,n=len(v),unknown=v.unknown.sum(),rate=v.unknown.mean()))
        write(out,run+'_qc',g.reset_index().replace({'phenotype':dict(zip(LABELS,DISPLAY))}))
    paired(maps,frames,out)
    tissue_models(out,geo)
    for name,data in [('geometry',geo),('geometry_class',groups),('marker16',markers),('modules',rna),('unknown',profile),('strata',strata),('sensitivity',sens)]:
        write(out,name,data)

def codex(out):
    d=pd.read_csv(R/'CRC17/patient_class_counts.csv')
    classes=['B','Epithelium','Leukocyte']
    target=pd.read_csv(R/'CRC17/confusion.csv',index_col=0)
    tab=d.pivot_table(index='reference',columns='prediction',values='n',aggfunc='sum',fill_value=0)
    np.testing.assert_array_equal(tab.loc[target.index,target.columns].values,target.values)
    patients=sorted(d.patient.unique())
    if len(patients)!=35:raise ValueError("Patient count")
    d=d[d.reference!='Outside']
    rng=np.random.default_rng(17)
    ix=rng.integers(len(patients),size=(10000,len(patients)))
    data=[]
    for label in classes:
        def totals(use):
            return d[use].groupby('patient').n.sum().reindex(patients,fill_value=0).to_numpy()
        ref=d.reference==label; pred=d.prediction==label
        c=np.array([totals(ref),totals(pred),totals(ref&pred),totals(ref&(d.prediction!='Unknown'))]).T
        def calc(a):
            n,p,tp,assigned=a.T
            return np.array([assigned/n,tp/n,tp/p,2*tp/(n+p)])
        counts=c.sum(axis=0)
        obs=calc(counts)
        ci=np.quantile(calc(c[ix].sum(axis=1)),[.025,.975],axis=1)
        row=dict(reference=label,n=counts[0],called_as=counts[1],correct=counts[2],covered=counts[3])
        for k,v,(l,h) in zip(['coverage','recall','precision','F1'],obs,ci.T):
            row.update({k:v,k+'_lo':l,k+'_hi':h})
        data.append(row)
    write(out,'codex_classes',data)

def focus_summary(out):
    d=pd.read_csv(R/'focus/focus.csv')
    if len(d)!=80 or d.duplicated(['site','z']).any() or d.site.nunique()!=16:raise ValueError("Incomplete focus test")
    if not np.all((~d.z.between(11,23)).astype(int)==d.out_of_focus):raise ValueError('Focus coding')
    with np.load(R/'focus/focus_masks.npz') as masks:
        order=[(int(z),str(site)) for z in masks['planes'] for site in masks['sites']]
        if order!=list(zip(d.z,d.site)):raise ValueError("Field mismatch")
        n=np.unpackbits(masks['packed'],axis=2)
        if n.shape!=(80,3,520*696) or not (d.pixels==520*696).all():raise ValueError("Image mismatch")
        np.testing.assert_array_equal(n.sum(axis=2),d[['flagged','initial','final']].to_numpy())
        np.testing.assert_array_equal(n[:,2].astype(bool),n[:,1].astype(bool)&~n[:,0].astype(bool))
    np.testing.assert_allclose(d.fraction,d.flagged/d.pixels)
    d['fraction']=d.flagged/d.pixels
    write(out,'focus_planes',d.groupby('z').fraction.agg(['size','min','median','max']).reset_index())
    a=pd.DataFrame([dict(site=site,concordance=auc(g)) for site,g in d.groupby('site')])
    write(out,'focus_site',a)
    write(out,'focus_auc',[dict(n=len(d),fields=len(a),pooled=auc(d),within_site=a.concordance.mean())])

def run(out):
    cells(out)
    summarize(R/'refit',out)
    codex(out)
    focus_summary(out)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    g=p.add_mutually_exclusive_group(required=True)
    g.add_argument('--check',action='store_true')
    g.add_argument('--output',type=Path)
    a=p.parse_args()
    if a.check:
        with tempfile.TemporaryDirectory() as tmp:
            dest=Path(tmp)
            run(dest)
            archive=R/'extended'
            expected={f.name for f in archive.glob('*.csv')}
            if expected!={f.name for f in dest.glob('*.csv')} or len(expected)<16:raise ValueError("Incomplete extended tables")
            for f in expected:
                if (dest/f).read_bytes()!=(archive/f).read_bytes():raise ValueError(f)
            print('Extended tables agree:',len(expected))
    else:
        a.output.mkdir(parents=True)
        run(a.output)
