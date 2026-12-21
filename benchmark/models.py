"""Predict on fixed two-channel fields. No annotation is read here."""
import argparse, time, csv, hashlib
from pathlib import Path
import numpy as np
import tifffile as tif

def check(p,sha):
    if hashlib.sha256(p.read_bytes()).hexdigest()!=sha:
        raise ValueError(f"Unexpected checkpoint {p}")

def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("model",choices=["cellsam","cpsam"])
    cli.add_argument("inputs",type=Path)
    cli.add_argument("output",type=Path)
    cli.add_argument("--weights",type=Path)
    a=cli.parse_args()
    a.output.mkdir(exist_ok=False,parents=True)
    import torch
    if a.model == "cellsam":
        original_torch_load = torch.load
        def trusted_torch_load(*load_args, **load_kwargs):
            load_kwargs.setdefault("weights_only", False)
            return original_torch_load(*load_args, **load_kwargs)
        torch.load = trusted_torch_load
    np.random.seed(17)
    torch.manual_seed(17)
    if not torch.cuda.is_available():
        raise RuntimeError("These benchmark settings require CUDA")
    if a.model=="cellsam":
        from cellSAM import cellsam_pipeline
        import sys
        sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts/step03_cell_segmentation/scripts"))
        from cellsam_segment_mirrored import checked_predict
        p=a.weights or Path.home()/".cellsam_assets/cellsam_base_v1.1.pt"
        check(p,'fc09b0c4ed0351fd9e61c0e12f465fd3053ea381080f1eda601984011758cce4')
        def predict(x):
            y,tiles=checked_predict(cellsam_pipeline,x,model_path=str(p),chunks=256,block_size=400,overlap=56,
                    iou_depth=56,iou_threshold=.5,bbox_threshold=.2,use_wsi=True,
                    gauge_cell_size=False,swap_channels=False,low_contrast_enhancement=False)
            with (a.output/f"{file.stem}_{support}_tiles.csv").open("w",newline="") as fd:
                writer=csv.DictWriter(fd,fieldnames=tiles[0])
                writer.writeheader()
                writer.writerows(tiles)
            return y
    else:
        from cellpose import models
        p=a.weights or Path.home()/".cellpose/models/cpsam"
        check(p,'e1440429eb384f95afe32bcba6510f90d518eaedc917ede549bed6804004abe2')
        model=models.CellposeModel(gpu=True,pretrained_model=str(p))
        def predict(x):
            return model.eval(x,channel_axis=-1,normalize=True,diameter=None,
                              flow_threshold=.4,cellprob_threshold=0.,batch_size=4)[0]
    files=sorted(a.inputs.glob("*.npz"))
    if not files:
        raise ValueError("No NPZ inputs")
    with (a.output/"runtime.csv").open("w",newline="") as f:
        out=csv.writer(f)
        out.writerow(["field","support","seconds","peak_torch_MiB"])
        for file in files:
            with np.load(file) as data:
                for support in (data.files[1:] if a.model=="cellsam" else data.files[1:2]):
                    x=np.stack([np.zeros_like(data["nuclear"]),data["nuclear"],data[support]],axis=-1)
                    print(file.stem,support,flush=True)
                    torch.cuda.reset_peak_memory_stats()
                    start=time.perf_counter()
                    y=np.asarray(predict(x)).squeeze()
                    if y.shape!=x.shape[:2] or not np.isfinite(y).all() or (y<0).any() or not np.array_equal(y,y.astype("uint32")):
                        raise ValueError("Invalid model output")
                    out.writerow([file.stem,support,round(time.perf_counter()-start,3),round(torch.cuda.max_memory_allocated()/2**20)])
                    f.flush()
                    tif.imwrite(a.output/f"{file.stem}_{support}.tif",y.astype("uint32"))
if __name__=="__main__":
    # Serialize GPU memory allocation across separate Windows benchmark processes.
    import os, tempfile
    if os.name=="nt":
        import msvcrt
        with (Path(tempfile.gettempdir())/"comet_models.lock").open("a+b") as fd:
            while True:
                try:
                    fd.seek(0)
                    msvcrt.locking(fd.fileno(),msvcrt.LK_NBLCK,1)
                    break
                except OSError as e:
                    if e.errno!=13:raise
                    time.sleep(2)
            main()
    else:
        main()
