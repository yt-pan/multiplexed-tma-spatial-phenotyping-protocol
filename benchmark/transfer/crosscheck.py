"""Independent checks of primary point matching, T/B tallies and strict instance scores."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix,hstack,eye
from scipy.sparse.csgraph import min_weight_full_bipartite_matching
from scipy.spatial.distance import cdist
from skimage.filters import threshold_otsu
import sys

def centers(folder):
    pairs=pd.read_csv(folder/'pairings.csv')
    points=pd.read_csv(folder/'points.csv')
    meta=pd.read_csv(folder/'tiles.csv')
    main=pd.read_csv(folder/'pooled.csv').query("matching=='one_to_one' and px==7")
    assert len(main)==6
    for model in ('cellsam','cpsam'):
        data=pairs[pairs.model==model].merge(points,on=['tile','point'],validate='one_to_one')
        assert len(data)==6570
        classes=[]
        with np.load(folder/(model+'.npz')) as a:
            for t,g in data.groupby('tile'):
                # Solve a sparse rectangular assignment with private dummy columns.
                xy=a[t+'_xy']
                ids=pd.Index(a[t+'_id'])
                D=cdist(g[['x','y']],xy)
                cost=csr_matrix(np.where(D<=7,D+1,0))
                alt=hstack([cost,eye(len(g),format='csr')*(9*len(g))],format='csr')
                i,j=min_weight_full_bipartite_matching(alt)
                sel=j<len(xy)
                used=g.cell_id!=0
                assert used.sum()==sel.sum() and g.cell_id[used].is_unique
                assert ids.is_unique and not (ids==0).any()
                c=ids.get_indexer(g.cell_id)
                assert np.array_equal(used,c>=0)
                dist=D[np.arange(len(g))[used],c[used]]
                assert (dist<=7).all() and g.distance[~used].isna().all()
                np.testing.assert_allclose(dist,g.distance[used],rtol=1e-8)
                np.testing.assert_allclose(dist.sum(),D[i[sel],j[sel]].sum(),atol=1e-8)
                if meta.set_index('tile').at[t,'channel3']!='CD20':continue
                q=g[['tile','reference']].copy()
                h=[v>threshold_otsu(v) for v in [a[t+'_CD3'],a[t+'_CD20']]]
                threshold=h[0].astype(int)+2*h[1]
                threshold[threshold==3]=0
                for u in ['raw','p99','otsu']:
                    z=threshold if u=='otsu' else a[t+'_'+u]
                    q[u]=np.r_[z,4][c]
                classes.append(q)
        q=pd.concat(classes)
        assert len(q)==5620
        for row in main[main.model==model].itertuples():
            tab=pd.crosstab(q.reference,q[row.units]).reindex(columns=range(5),fill_value=0)
            f=[]
            for i,k in enumerate(['T','B'],1):
                tp=tab.at[k+' cell',i]
                n=tab.loc[k+' cell'].sum()
                called=tab[i].sum()
                assert tp==getattr(row,'tp'+k) and called==getattr(row,'pred'+k)
                f.append(2*tp/(n+called))
            assert tab.drop(index=['T cell','B cell'])[[1,2]].sum().sum()==row.negative_called
            np.testing.assert_allclose([*f,np.mean(f)],[row.T_F1,row.B_F1,row.macro_F1],atol=1e-9)
    print('Sparse assignment optimum, recorded distances, confusion counts and primary F1 agree for both models.')

def instances(folder):
    frame=pd.read_csv(folder/'instances.csv').set_index(['field','method'])
    for p in sorted((folder/'packed').glob('*.npz')):
        with np.load(p) as data:
            for m in ['cellsam','cpsam','watershed']:
                a,b=data['ref'],data[m]
                na,nb=(len(np.unique(x[x!=0])) for x in (a,b))
                hits=[]
                for label in np.unique(a[a>0]):
                    fg=a==label
                    for k in np.unique(b[fg & (b>0)]):
                        iou=np.sum(fg&(b==k))/np.sum(fg|(b==k))
                        if iou>.5:hits.append(iou)
                row=frame.loc[p.stem,m]
                assert (na,nb,len(hits))==(row.nref,row.npred,row.tp)
                np.testing.assert_allclose([row.f1,row.pq],np.array([len(hits),sum(hits)])*2/(na+nb),atol=1e-9)
    print('Direct binary overlap of every intersecting pair confirms all ten fields and three methods.')

if __name__=='__main__':
    root=Path(__file__).resolve().parents[1]/'results/transfer'
    instances(root/'aguado')
    centers(root/'immunet')
