"""Check published metrics from included inputs and masks in a temporary directory."""
from pathlib import Path
import shutil,sys,tempfile,subprocess,hashlib
import pandas as pd
import numpy as np
import json
import tifffile as tif
from score import compare,metrics
base=Path(__file__).resolve().parent
src=base/"results"
for r in json.loads((base/"sources.json").read_text(encoding="utf-8-sig")):
    if not r["key"].endswith("GTLabelImage.tif") or r["key"].startswith("MIBI-Breast"):continue
    path=src/"he"/r["key"]
    with path.open('rb') as f:
        if "md5:"+hashlib.md5(f.read()).hexdigest()!=r["checksum"]:raise ValueError(path)
with tempfile.TemporaryDirectory() as name:
    w=Path(name)
    for folder in ["fields","he","sam","cp","mm","mmcp","mmsam","methods_cd45"]:
        shutil.copytree(src/folder,w/folder)
    for cmd in [["score.py"],["score.py","--melanoma"],["stratify.py"]]:
        subprocess.run([sys.executable,base/cmd[0],w,*cmd[1:]],check=True)
    for file in ["scores.csv","mmscores.csv","strata.csv","stratified_errors.csv","supplementary/segmentation_marker_variants_scores.csv"]:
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
for run in ["crop","full","swap"]:
    x=pd.read_csv(src/"tonsil"/(run+"_QV20.csv"))
    hits=(x[["MS4A1","CD79A"]].sum(axis=1)>0).groupby(x.phenotype).sum()
    given=rna[(rna.run==run)&(rna.module=="B_RNA")].set_index("phenotype").positive
    pd.testing.assert_series_equal(hits.reindex(given.index,fill_value=0).sort_index(),given.sort_index(),check_names=False)
print("Six annotated fields and CODEX patient bootstrap agree.",interval)

# The tutorial compares the Step 3 masks and averages over fields. The
# independent pooled comparison above uses its own preprocessing settings.
primary=src/"validation_primary"
breast=primary/"comet_breast"
truth=pd.read_csv(breast/"metrics.csv").set_index(["relative_path","method"],verify_integrity=True)
manifest=pd.read_csv(breast/"segmentation_manifest.csv").set_index(["relative_path","method"],verify_integrity=True)
assert set(truth.index)==set(manifest.index) and len(truth)==21
with np.load(breast/"labels.npz") as masks:
    assert len(masks.files)==21
    for (field,method),row in truth.iterrows():
        stem=Path(field).stem
        ref=tif.imread(src/"he"/(stem+"_GTLabelImage.tif"))
        pred=masks["NS"+stem[-2:]+"_"+method]
        calc=metrics(pd.DataFrame([compare(ref,pred)[0]])).iloc[0]
        assert calc.npred==manifest.loc[(field,method),"cell_count"]
        np.testing.assert_allclose(calc,row[calc.index].astype(float),rtol=1.e-9)
means=pd.read_csv(breast/"method_summary.csv",index_col="method")
pd.testing.assert_frame_equal(truth.groupby(level="method")[means.columns].mean(),means.sort_index())
assert means.f1.idxmax()==json.loads((breast/"selection.json").read_text())["selected_method"]
core=primary/"core03_crop"
summary=json.loads((core/"summary.json").read_text())
manifest=pd.read_csv(core/"segmentation_manifest.csv").set_index("method",verify_integrity=True)
labels=base.parent/"examples/core03/reference/instances.tiff"
assert hashlib.sha256(labels.read_bytes()).hexdigest()==manifest.loc["cellsam","mask_sha256"]
assert len(np.unique(tif.imread(labels)))-1==manifest.loc["cellsam","cell_count"]==summary["segmented_cells"]
with np.load(src/"tonsil/crop.npz") as z:
    np.testing.assert_array_equal(z["mask"],tif.imread(labels))
    assert pd.Series(z["labels"]).value_counts().to_dict()==summary["phenotype_counts"]
print("Verified all 21 tutorial masks, field means, selection and Core03 CellSAM reference.")
