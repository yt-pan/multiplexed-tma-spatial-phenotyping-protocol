"""Shared measurement and fitting code. No annotations are used to assign phenotypes."""
import os,subprocess,sys,json
from pathlib import Path
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[2]
sys.path[:0]=[str(ROOT/'scripts'/s/'scripts') for s in ['step07_single_cell_features','step09_prepare_celesta']]
from extract_single_cell_features import per_label_top_stats
from prepare_celesta_input import marker_units

class Labels:
    def __init__(self,m):
        assert m.ndim==2 and np.all(m>=0) and np.all(m==np.floor(m))
        self.shape=m.shape
        pos=np.flatnonzero(m)
        self.order=order=pos[np.argsort(m.ravel()[pos],kind='stable')]
        self.ids,self.start,self.count=np.unique(m.ravel()[order],return_index=True,return_counts=True)
        y,x=np.unravel_index(order,m.shape)
        self.data=pd.DataFrame({'Y':np.add.reduceat(y,self.start)/self.count,'X':np.add.reduceat(x,self.start)/self.count},index=self.ids)
    def signal(self,image):
        if image.shape!=self.shape or not np.isfinite(image).all():raise ValueError('Invalid image')
        values=image.ravel()[self.order].astype('float64')
        return per_label_top_stats(self.ids,self.start,self.count,values,.5,'mean'),np.add.reduceat(values,self.start)/self.count

def fit(job,title,frame,signature,mode):
    job=job.resolve()
    job.mkdir(parents=True)
    ref=pd.read_csv(signature)
    markers=ref.columns[2:].tolist()
    if frame.index.has_duplicates or list(frame.columns)!=['Y','X',*markers]:raise ValueError('Row IDs or marker order')
    data=frame.copy()
    data.index=[f'{title}_{int(k)}' for k in frame.index]
    info={'n':len(frame),'mode':mode,'status':'ok'}
    try:
        if isinstance(mode,str):
            x,f=marker_units(frame[markers],mode)
        else:
            x,f=frame[markers]*mode,dict.fromkeys(markers,mode)
        data[markers]=x.to_numpy()
        info.update({'factor_'+m:v for m,v in f.items()})
        data.to_csv(job/'input.csv')
        env=dict(os.environ,R_PROFILE_USER=str(ROOT/'examples/core03/seed.R'),OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1')
        with (job/'fit.log').open('w') as log:
            r=subprocess.run([os.environ.get('R_SCRIPT_BIN','Rscript'),ROOT/'scripts/step10_celesta/run_celesta.R','--input_table',job/'input.csv',
                 '--signature_matrix',signature.resolve(),'--output_dir',job,'--project_title',title,
                 '--max_iteration','10','--cell_change_threshold','0.01','--seed','17'],cwd=job,stdout=log,stderr=subprocess.STDOUT,env=env)
        if r.returncode:
            error=(job/'fit.log').read_text(errors='replace')
            if not any(m in error for m in ['No fitted mixture','nonconstant markers']):raise RuntimeError(error[-750:])
            info['status']='mixture failed'
    except ValueError as exc:
        if not str(exc).startswith('Nonpositive'):raise
        info['status']='invalid percentile'
    if info['status']=='ok':
        pred=pd.read_csv(job/'celesta_cell_assignments.csv',index_col=0)['Final cell type']
        if not pred.index.is_unique or set(pred.index)!=set(data.index) or not pred.isin([*ref.Cell_type,'Unknown']).all():raise ValueError('Invalid assignments')
        pred=pred.replace({
            'T_Thelp':'T', 'T_Treg':'T', 'T_Tcyt':'T', 'T_Tmemory':'T',
        })
        pred=pred.loc[data.index];pred.index=frame.index
        info['seeds']='|'.join(map(str,pd.read_csv(job/'gmm_seeds.csv').seed))
    else:pred=pd.Series('Fit failure',index=frame.index)
    (job/'status.json').write_text(json.dumps(info,allow_nan=False))
    return pred,info
def discrimination(target,values):
    """Mann-Whitney AUROC and step-integrated precision at grouped thresholds."""
    keep=target.isin([0,1])
    y=target.loc[keep].to_numpy()==1
    x=np.asarray(values)[keep.to_numpy()]
    if not y.any() or y.all():return np.nan,np.nan
    _,i,n=np.unique(x,return_inverse=True,return_counts=True)
    tp=np.bincount(i,weights=y,minlength=len(n))
    fp=n-tp
    auc=(tp*(np.cumsum(fp)-fp/2)).sum()/(tp.sum()*fp.sum())
    ap=(tp[::-1]*np.cumsum(tp[::-1])/np.cumsum(n[::-1])).sum()/tp.sum()
    return auc,ap
def save(out,name,rows):
    out.mkdir(exist_ok=True,parents=True)
    pd.DataFrame(rows).to_csv(out/(name+'.csv'),index=False,float_format='%.10g',lineterminator='\n')
