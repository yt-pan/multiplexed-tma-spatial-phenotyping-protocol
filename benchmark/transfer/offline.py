"""Test the bundled cross-platform summaries, with no R, GPU, model weights or image downloads."""
import sys,json,tempfile
from pathlib import Path
import pandas as pd,numpy as np
from immune_score import analyze,compact
from tissue import score
from measure import ROOT
sys.path.insert(0,str(ROOT/'benchmark'))
from score import compare,metrics
DATA=ROOT/'benchmark/results/transfer'

def check(src=DATA):
    from mask_check import validate
    validate(src)
    from resolution import compute
    from lung_audit import run
    run(src/'lung')
    audit=src/'audit'
    qual=json.loads((audit/'qual.json').read_text())
    im=json.loads((audit/'immune.json').read_text())
    assert im['complete'] and im['matched_validation_files']==108 and im['members_read']==1486
    assert not qual['complete'] and qual['members_read']==len(pd.read_csv(audit/'qual_members.csv'))==9
    pd.testing.assert_frame_equal(compute(src/'resolution'),pd.read_csv(src/'resolution/scale.csv'),rtol=1e-8,atol=1e-9)
    print('Archive audit records and scale comparisons checked. QualIFAI is incomplete.')
    pan=src/'panm'
    scores=pd.read_csv(pan/'panm_scores.csv')
    fields=pd.read_csv(pan/'panm_fields.csv')
    assert len(fields)==15 and len(scores)==267 and scores.present.all()
    assert fields.rows.sum()==1118874 and fields.n_csv.sum()==90642 and fields.duplicate_extra.sum()==5472
    assert (scores.n0+scores.n1+scores.nonbinary).sum()==fields.rows.sum()-fields.duplicate_extra.sum()
    for c in ['top_auc','mean_auc','top_ap','mean_ap']:
        assert scores[c].notna().equals((scores.n1>0)&(scores.n0>0)) and scores[c].dropna().between(0,1).all()
    assert scores.top_auc.count()==251
    mat=pd.read_csv(pan/'panm_matrix.csv')
    runs=pd.read_csv(pan/'panm_fit.csv')
    assert len(runs)==18 and (runs.status=='ok').all()
    for row in runs.itertuples():
        g=mat[(mat.fov==row.fov)&(mat['mode']==row.mode)]
        assert g.n.sum()==row.n and g.loc[g.prediction=='Unknown','n'].sum()==row.n_unknown
        assert g.loc[g.prediction==g.reference,'n'].sum()==row.agree
        assert row.restricted+row.other_binary+row.missing+row.nonbinary==row.n
    print('Pan-M denominators, ranges and all 18 pattern tables agree. Use panm.py and Gold Standard to regenerate the signal rankings.')
    seg=src/'aguado'
    reported=pd.read_csv(seg/'instances.csv').set_index(['field','method'])
    fresh=[]
    for path in sorted((seg/'packed').glob('*.npz')):
        with np.load(path) as a:
            for method in ['cellsam','cpsam','watershed']:
                v,idx,hits=compare(a['ref'],a[method])
                fresh.append(dict(field=path.stem,method=method,**v))
    assert len(fresh)==30
    rows=pd.DataFrame(fresh)
    pool=rows.groupby('method',as_index=False).sum(numeric_only=True)
    pool['field']='Pooled'
    for r in metrics(pd.concat([rows,pool])).to_dict('records'):
        row=reported.loc[r['field'],r['method']]
        for col in ['tp','fp','fn','precision','recall','f1','dice','pq','nref','npred']:
            np.testing.assert_allclose(row[col],r[col],rtol=1.e-8,atol=1.e-9,equal_nan=True)
    print('All ten additional manual whole-cell fields and three pooled comparisons agree.')
    for panel,table,stages,n in [('twi','twi.csv',['initial','final'],2),('lung','lung.csv',['initial','final','otsu'],32)]:
        frame=pd.read_csv(src/panel/table,dtype={'image':str})
        assert len(frame)==n*len(stages) and frame.image.nunique()==n
        for key,g in frame.groupby('image'):
            with np.load(src/panel/(key+'_masks.npz')) as z:
                def unpack(c):return np.unpackbits(z[c],count=int(np.prod(z['shape']))).reshape(z['shape']).astype(bool)
                assert not (unpack('final')&~unpack('initial')).any()
                for k in stages:
                    v=score(k,unpack('reference'),unpack(k))
                    for col in ['tp','tn','fp','fn','sensitivity','specificity','dice','iou']:
                        np.testing.assert_allclose(v[col],g.set_index('stage').at[k,col],atol=1e-9,rtol=1e-8)
        print(panel,n,'reference and output mask comparisons agree.')
    src=src/'immunet'
    meta=pd.read_csv(src/'tiles.csv')
    fits=pd.read_csv(src/'fits.csv')
    eligible=meta[meta.channel3=='CD20']
    assert len(fits)==392 and set(fits.tile)==set(eligible.tile)
    assert len(eligible)==98 and eligible.n.sum()==5620 and eligible.slide.nunique()==43
    assert eligible[eligible.train_slide==1].slide.nunique()==40
    assert not fits.duplicated(['model','tile','mode']).any()
    for model in ['cellsam','cpsam']:
        with np.load(src/(model+'.npz')) as arr:
            for r in fits[fits.model==model].itertuples():
                a=arr[r.tile+'_'+r.mode]
                assert len(a)==r.n and ((a==1).sum(),(a==2).sum(),(a==0).sum())==(r.nT,r.nB,r.nUnknown)
                for key in ['DAPI','CD3','FOXP3','CD20','CD45RO','CD8']:
                    v=arr[r.tile+'_'+key]
                    assert len(v)==r.n and np.isfinite(v).all()
                if r.status=='ok':
                    subtype=arr[r.tile+'_'+r.mode+'_subtype']
                    assert np.isin(subtype,range(6)).all()
                    np.testing.assert_array_equal(np.array([0,1,1,1,1,2])[subtype],a)
                assert (a==3).sum()==(0 if r.status=='ok' else r.n)
            for t in set(meta.tile)-set(eligible.tile):
                assert {k for k in arr.files if k.startswith(t+'_')}=={t+'_id',t+'_xy'}
    with tempfile.TemporaryDirectory() as work:
        analyze(src,Path(work))
        for f in sorted(Path(work).glob('*.csv')):
            pd.testing.assert_frame_equal(pd.read_csv(f),pd.read_csv(src/f.name),rtol=1.e-8,atol=1.e-9)
            print(f.name,'agrees')
        rendered=Path(work)/"compact"
        compact(src,rendered)
        published=src.parents[1]/"validation_primary/immunet"
        for f in rendered.glob("*.csv"):
            pd.testing.assert_frame_equal(pd.read_csv(f),pd.read_csv(published/f.name))
        assert json.loads((rendered/"summary.json").read_text())==json.loads((published/"summary.json").read_text())
    print('All sampled-point, matching, bootstrap and tutorial tables agree.')
if __name__=='__main__':check()
