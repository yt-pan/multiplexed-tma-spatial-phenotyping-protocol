"""Check published metrics from included inputs and masks in a temporary directory."""
from pathlib import Path
import shutil,sys,tempfile,subprocess,hashlib
import pandas as pd
import numpy as np
import json
base=Path(__file__).resolve().parent
src=base/"results"
for r in json.loads((base/"sources.json").read_text(encoding="utf-8-sig")):
    if not r["key"].endswith("GTLabelImage.tif") or r["key"].startswith("MIBI-Breast"):continue
    path=src/"he"/r["key"]
    with path.open('rb') as f:
        if "md5:"+hashlib.file_digest(f,"md5").hexdigest()!=r["checksum"]:raise ValueError(path)
with tempfile.TemporaryDirectory() as name:
    w=Path(name)
    for folder in ["fields","he","sam","cp","mm","mmcp","mmsam","methods_cd45"]:
        shutil.copytree(src/folder,w/folder)
    for cmd in [["score.py"],["score.py","--melanoma"],["stratify.py"]]:
        subprocess.run([sys.executable,base/cmd[0],w,*cmd[1:]],check=True)
    for file in ["scores.csv","mmscores.csv","strata.csv","stratified_errors.csv"]:
        pd.testing.assert_frame_equal(pd.read_csv(src/file),pd.read_csv(w/file),rtol=1e-10,atol=1e-10)
x=pd.read_csv(src/"CRC17/by_patient.csv")
n,correct,assigned=x[["n","correct","called"]].sum()
assert (len(x),n,correct,assigned)==(35,178075,72563,91912)
m=x[["n","correct"]].to_numpy()
sample=m[np.random.default_rng(17).integers(len(m),size=(10000,len(m)))].sum(axis=1)
interval=np.quantile(sample[:,1]/sample[:,0],[.025,.975])
np.testing.assert_allclose(interval,[.37296193,.44093333],atol=1e-7)
texture=pd.read_csv(src/"texture/texture.csv")
q=texture.groupby(["sigma","region"])[["reference_pixels","low_texture"]].sum()
assert q.loc[(6,"inner")].tolist()==[252206,207596] and q.loc[(3,"inner")].tolist()==[252206,137]
rna=pd.read_csv(src/"projectRNA/detection.csv").query("quality=='QV20' and dx==0 and dy==0")
assert len(rna)==36 and rna.loc[(rna.run=="crop")&(rna.phenotype=="CD20+ B cells")&(rna.module=="B_RNA"),"positive"].item()==584
print("Six annotated fields and CODEX patient bootstrap agree.",interval)
