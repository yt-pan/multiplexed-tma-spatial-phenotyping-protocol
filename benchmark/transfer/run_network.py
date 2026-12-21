"""Bound per-process memory and resume only verified GPU batches. Use the relevant model's Python."""
import sys,hashlib,os,shutil,subprocess,json,argparse,time,csv
from pathlib import Path

def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for buf in iter(lambda:f.read(2**20),b''):h.update(buf)
    return h.hexdigest()

def publish(src,dest):
    if dest.exists():
        if sha(src)!=sha(dest):raise ValueError('A previous file differs: '+str(dest))
        return
    temp=dest.with_name(dest.name+'.part')
    shutil.copyfile(src,temp)
    if sha(src)!=sha(temp):raise IOError(temp)
    temp.replace(dest)

def run(model,inputs,out):
    runner=Path(__file__).resolve().parents[1]/'models.py'
    if model=='cpsam' and not (Path.home()/'.cellpose/models/cpsam').is_file():
        from cellpose import models
        models.cache_CPSAM_model_path()
    files=sorted(inputs.glob('*.npz'))
    if not files:raise ValueError('Empty input')
    out.mkdir(exist_ok=True,parents=True)
    jobs=out/'batches'
    marker=jobs/'input.json'
    chunk=1 if model=='cellsam' else 15
    summary=dict(model=model,batch_size=chunk,runner=sha(runner),inputs={p.name:sha(p) for p in files})
    if marker.exists():
        if json.loads(marker.read_text())!=summary:raise ValueError('Changed inputs, driver or model. Use a fresh output folder.')
    else:
        if any(out.iterdir()):raise FileExistsError('Use an empty destination for a new run')
        jobs.mkdir()
        marker.write_text(json.dumps(summary,indent=2))
    timing=[]
    for i in range(0,len(files),chunk):
        group=files[i:i+chunk]
        folder=jobs/f'{i:04d}'
        folder.mkdir(exist_ok=True)
        ok=folder/'complete.json'
        if not ok.exists():
            # A failed worker remains available for inspection and has no completion marker.
            batch=folder/str(time.time_ns())
            work=batch/'input';work.mkdir(parents=True)
            for f in group:
                try:os.link(f,work/f.name)
                except OSError:shutil.copyfile(f,work/f.name)
            print(model,i+1,'through',i+len(group),'of',len(files),flush=True)
            with (batch/'run.log').open('w') as log:
                subprocess.run([sys.executable,str(runner),model,str(work),str(batch/'pred')],
                    env=dict(os.environ,OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1'),
                    stdout=log,stderr=subprocess.STDOUT,check=True)
            expected={f.stem+'_support.tif' for f in group}
            pred=batch/'pred'
            if {f.name for f in pred.glob('*.tif')}!=expected:raise ValueError('Unexpected output set')
            rec=dict(batch=batch.name,files={f.name:sha(f) for f in sorted(pred.iterdir())})
            temp=ok.with_suffix('.tmp')
            temp.write_text(json.dumps(rec,indent=2))
            temp.replace(ok)
        rec=json.loads(ok.read_text())
        pred=folder/rec['batch']/'pred'
        for name,h in rec['files'].items():
            if Path(name).name!=name or sha(pred/name)!=h:raise ValueError('Cached output failed verification: '+name)
            if name!='runtime.csv':publish(pred/name,out/name)
        with (pred/'runtime.csv').open(newline='') as f:
            table=csv.reader(f);header=next(table)
            timing.extend(table)
    assert len(files)==len(timing)
    with (out/'runtime.csv').open('w',newline='') as f:
        writer=csv.writer(f);writer.writerow(header);writer.writerows(timing)
    print(model,len(timing),'outputs verified.',flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('model',choices=['cellsam','cpsam'])
    p.add_argument('inputs',type=Path)
    p.add_argument('output',type=Path)
    a=p.parse_args()
    run(a.model,a.inputs.resolve(),a.output.resolve())
