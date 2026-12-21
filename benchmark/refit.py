"""Spatial sensitivity of CELESTA. Run from Protocol. See RC3_DESIGN.md."""
import argparse,csv,os,subprocess
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import pandas as pd
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
RUNS=['full','crop','swap']
TYPES=pd.read_csv(ROOT/'examples/core03/signature.csv').Cell_type.tolist()
LABELS=['CD20+ B cells',*[c for c in TYPES if c!='CD20+ B cells'],'Unknown']
K=len(LABELS)

def prepare(source,dest):
    """Keep exact decimal strings, row order and source identifiers."""
    dest.mkdir(parents=True)
    for tag in RUNS:
        folder=source[tag]/('prepared' if tag=='swap' else '09_prepared')
        c=source[tag]/'10_celesta'
        for name,f in [('input',folder/'celesta_input.csv'),('calls',c/'celesta_cell_assignments.csv'),('seeds',c/'gmm_seeds.csv'),('signature',folder/'celesta_signature_matrix.csv')]:
            (dest/f'{tag}_{name}.csv').write_bytes(f.read_bytes())

def run(tag,seed,a):
    src=a.inputs
    d=a.work/tag/str(seed)
    d.mkdir(parents=True)
    with (src/f'{tag}_input.csv').open(encoding='utf-8-sig',newline='') as f:
        header,*rows=list(csv.reader(f))
    if header[1:3]!=['Y','X']:raise ValueError(header)
    ids=[row[0] for row in rows]
    if len(ids)!=len(set(ids)):raise ValueError('Duplicate cell IDs')
    order=np.random.default_rng(seed).permutation(len(ids)) if seed else range(len(ids))
    with (d/'input.csv').open('w',newline='',encoding='utf8') as f:
        writer=csv.writer(f)
        writer.writerow(header)
        writer.writerows([[r[0],*rows[i][1:3],*r[3:]] for r,i in zip(rows,order)])
    env=dict(os.environ,R_PROFILE_USER=str(ROOT/'examples/core03/seed.R'),OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1')
    with (d/'fit.log').open('w') as f:
        r=subprocess.run([a.rscript,ROOT/'scripts/step10_celesta/run_celesta.R','--input_table',d/'input.csv',
        '--signature_matrix',src/f'{tag}_signature.csv','--output_dir',d,'--project_title',tag,'--max_iteration','10',
        '--cell_change_threshold','0.01','--seed','17'],stdout=f,stderr=subprocess.STDOUT,env=env)
    print(tag,seed,r.returncode,flush=True)
    if r.returncode:return None
    pd.testing.assert_frame_equal(pd.read_csv(d/'gmm_seeds.csv'),pd.read_csv(src/f'{tag}_seeds.csv'))
    c=pd.read_csv(d/'celesta_cell_assignments.csv',index_col=0)['Final cell type']
    if not c.index.is_unique or set(c.index)!=set(ids) or not c.isin(LABELS).all():raise ValueError('Assignment integrity')
    return pd.Categorical(c.loc[ids],categories=LABELS).codes

def summarize(archive,out):
    records=[];per=[];trans=[]
    for tag in RUNS:
        with np.load(archive/f'{tag}_refits.npz') as data:
            ids=data['ids']; calls=data['calls']; seeds=data['seeds']
            if list(data['classes'])!=LABELS or list(seeds)!=[0,*range(1001,1021)]:raise ValueError(tag)
        if calls.shape!=(21,len(ids)) or np.any((calls<0)|(calls>=K)):raise ValueError('Missing fit')
        old=calls[0]
        for seed,y in zip(seeds,calls):
            changes=(y!=old)
            records.append([tag,seed,len(y),changes.sum(),changes.mean(),(y==K-1).sum(),
                            (changes&(y==K-1)).sum(),(changes&(old==K-1)).sum(),(changes&(old!=K-1)&(y!=K-1)).sum()])
            mat=np.bincount(K*old.astype(int)+y,minlength=K*K).reshape((K,K))
            for i,lab in enumerate(LABELS):trans.append([tag,seed,lab,*mat[i]])
        flips=(calls[1:]!=old).sum(axis=0)
        for i,lab in enumerate(LABELS+['All']):
            z=flips[old==i] if i<K else flips
            per.append([tag,lab,len(z),int((z>0).sum()),int((z>=10).sum()),float(z.mean()/20) if len(z) else np.nan])
    for name,cols,rows in [('refits',['run','permutation_seed','n','changed','fraction','unknown','to_unknown','from_unknown','named_switch'],records),
                           ('per_class',['run','baseline','n','ever_changed','changed_at_least_ten','mean_fraction'],per),
                           ('transitions',['run','permutation_seed','baseline',*LABELS],trans)]:
        pd.DataFrame(rows,columns=cols).to_csv(out/f'{name}.csv',index=False,lineterminator='\n',float_format='%.9f')
    print(pd.read_csv(out/'refits.csv').query('permutation_seed>0').groupby('run').changed.agg(['min','median','max']))

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for key in RUNS:p.add_argument('--'+key,type=Path)
    p.add_argument('--work',type=Path,required=True)
    p.add_argument('--inputs',type=Path,help='existing archived inputs instead of replay folders')
    p.add_argument('--jobs',type=int,default=2)
    p.add_argument('--rscript',default='Rscript')
    a=p.parse_args()
    a.work=a.work.resolve()
    a.work.mkdir(parents=True)
    if not a.inputs:
        if not all(getattr(a,k) for k in RUNS):p.error('Specify --inputs or all three completed runs')
        a.inputs=a.work/'inputs'
        prepare({k:getattr(a,k) for k in RUNS},a.inputs)
    a.inputs=a.inputs.resolve()
    out=a.work/'results'
    out.mkdir()
    seeds=[0,*range(1001,1021)]
    with ThreadPoolExecutor(max_workers=a.jobs) as pool:
        futures={(tag,s):pool.submit(run,tag,s,a) for s in seeds for tag in RUNS}
        for tag in RUNS:
            c=pd.read_csv(a.inputs/f'{tag}_calls.csv',index_col=0)['Final cell type']
            ids=pd.read_csv(a.inputs/f'{tag}_input.csv',index_col=0).index
            base=futures[tag,0].result()
            np.testing.assert_array_equal(base,pd.Categorical(c.loc[ids],categories=LABELS).codes)
            print(tag,'baseline identical',flush=True)
        for tag in RUNS:
            calls=[futures[tag,s].result() for s in seeds]
            if any(v is None for v in calls):raise RuntimeError(f'Incomplete fit for {tag}. Inspect fit logs.')
            ids=pd.read_csv(a.inputs/f'{tag}_input.csv',index_col=0).index
            np.savez_compressed(out/f'{tag}_refits.npz',ids=np.array(ids.tolist(),dtype='U'),seeds=seeds,classes=LABELS,calls=np.stack(calls))
    summarize(out,out)
