"""Create non-clinical controls for the own-image tutorial and verify its outputs."""
import argparse
from pathlib import Path
import json
import numpy as np
import pandas as pd
import tifffile as tif


def prepare(root):
    path = root / "study"
    masks = path / "other_masks"
    masks.mkdir(parents=True)
    rng = np.random.default_rng(42)
    names = ["Epithelial", "Membrane", "DNA", "Stromal", "Background"]
    stacks = []
    lines = ["Core ID,y,x"]
    for k, name in enumerate(["mask_07", "boundary-2"]):
        h = 288
        lines.append(f"{name},0:{h},{k*h}:{(k+1)*h}")
        y, x = np.indices((h, h))
        inside = np.hypot(y-144, x-144) < 131
        stack = rng.integers(50, 125, (5, h, h), dtype=np.uint16)
        stack[:4] += inside.astype(np.uint16)*190
        labels = np.zeros((h, h), dtype=np.uint16)
        for i, (a,b) in enumerate(zip(*np.where(inside[12::20,12::20])),1):
            r = (y-12-a*20)**2+(x-12-b*20)**2
            labels[r<=64] = i
            stack[2,r<=25] += rng.integers(3200,4800,dtype=np.uint16)
            stack[1,(r<=64)&(r>36)] += 3600
            for ch, positive in [(0,i%2),(3,1-i%2)]:
                stack[ch,r<=64] += np.uint16(rng.normal(2400 if positive else 380, 80))
        tif.imwrite(masks / f"Slide_QC_{name}.tiff",labels)
        stacks.append(stack)
    tif.imwrite(path / "Slide_QC.ome.tif", np.concatenate(stacks,axis=2), ome=True,
                photometric="minisblack", metadata={"axes":"CYX","Channel":{"Name":names},
                "PhysicalSizeX":0.47,"PhysicalSizeY":0.47})
    (path/"Slide_QC.csv").write_text("\n".join(lines+["empty,,"])+"\n")
    (path/"dye_map.json").write_text(json.dumps({"Epithelial":"Background"}))
    sig="Cell_type,Lineage_level,Epithelial,Stromal\nEpithelial cells,1_0_1,1,0\nStromal cells,1_0_2,0,1\n"
    (path/"signature.csv").write_text(sig)
    (path/"corrected.csv").write_text(sig.replace(",Epithelial,",",Epithelial_bgsubv1,"))


def verify(root):
    d=root/"analysis"
    cells=pd.read_csv(d/"08_qc/filtered_singlecell.csv")
    assert {"Epithelial","Membrane","DNA","Stromal","Background"}.issubset(cells)
    manifest=pd.read_csv(d/"phenotypes/cores.csv")
    assert len(manifest)==2 and set(manifest.core_id)=={"mask_07","boundary-2"}
    assert len(cells)==manifest.cells.sum()
    for row in manifest.itertuples():
        out=d/"phenotypes"/row.directory
        exported=pd.read_csv(out/"11_export/scope_input.csv")
        assert len(exported)==row.cells
        assert set(exported.CellID)==set(cells.loc[cells.core_id==row.core_id,"unique_cell_id"])
        assert set(exported.ImageID)=={row.slide_id+"_"+row.core_id}
        image=d/"05_merged"/row.slide_id/(row.slide_id+"_"+row.core_id+".tiff")
        with tif.TiffFile(image) as f:
            assert 'PhysicalSizeX="0.47"' in f.ome_metadata
            a=f.asarray()
        np.testing.assert_array_equal(a[:5],tif.imread(d/"01_input"/row.slide_id/image.name))
        if "Epithelial_bgsubv1" in cells:
            np.testing.assert_array_equal(a[-1],np.maximum(a[0].astype(float)-a[4],0))
            assert json.loads((d/"06_qc/step06_summary.json").read_text())["panels_ok"]==2
    print(manifest.to_string(index=False))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("action",choices=["prepare","verify"])
    p.add_argument("root",type=Path)
    args=p.parse_args()
    (prepare if args.action=="prepare" else verify)(args.root)
