"""Refit fixed input tables with five initial mixture seeds. Keep failures."""
from pathlib import Path
import os,subprocess,argparse
import pandas as pd
import numpy as np
root=Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser(description=__doc__)
p.add_argument("work",type=Path)
p.add_argument("--crop-only",action="store_true")
p.add_argument("--rscript",default="Rscript")
w=(a:=p.parse_args()).work.resolve()
dest=w/"stability"
dest.mkdir(parents=True)
os.environ.update(OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1",R_PROFILE_USER=str(root/"examples/core03/seed.R"))
rows=[]
def read(d):
    x=pd.read_csv(d/"celesta_cell_assignments.csv",index_col=0)["Final cell type"]
    if not x.index.is_unique or x.isna().any(): raise ValueError("Invalid assignments")
    return x
for tag in (["crop"] if a.crop_only else ["crop","core01","core02","core03","core04"]):
    source=w/"reference/09_prepared" if tag=="crop" else w/"rna17"/tag
    ref=read(w/"reference/10_celesta" if tag=="crop" else source)
    for seed in [17,31,47,61,89]:
        d=dest/tag/str(seed)
        d.mkdir(parents=True)
        with (d/"fit.log").open("w") as log:
            r=subprocess.run([a.rscript,root/"scripts/step10_celesta/run_celesta.R","--input_table",source/"celesta_input.csv",
                "--signature_matrix",source/"celesta_signature_matrix.csv","--output_dir",d,"--project_title",tag,
                "--max_iteration","10","--cell_change_threshold","0.01","--seed",str(seed)],stdout=log,stderr=subprocess.STDOUT)
        row=dict(input=tag,start=seed,n=len(ref),status=r.returncode)
        if not r.returncode:
            y=read(d)
            assert set(ref.index)==set(y.index)
            z=y.loc[ref.index]
            if seed==17 and not z.equals(ref):raise ValueError("Baseline did not reproduce")
            row.update(changed=int((z!=ref).sum()),B=int((z=="CD20+ B cells").sum()),unknown=int((z=="Unknown").sum()),
                       seeds=" / ".join(map(str,pd.read_csv(d/"gmm_seeds.csv").seed)))
        rows.append(row)
        print(row,flush=True)
        pd.DataFrame(rows).to_csv(dest/"stability.csv",index=False)
failed={(r["input"],r["start"]) for r in rows if r["status"]}
for tag,seed in failed:
    message=(dest/tag/str(seed)/"fit.log").read_text(errors="replace")
    if "No fitted mixture with the five fixed initializations" not in message: raise RuntimeError(message[-600:])
if a.crop_only:raise SystemExit(0)
if failed!={("core04",31),("core04",47)}:raise SystemExit(f"Different failure pattern from reference: {failed}")
print("Confirmed two reference mixture-fit failures on Core04. See status column.")
