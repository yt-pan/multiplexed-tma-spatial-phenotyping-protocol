"""Fetch or verify Brown et al. images and masks and export channel pairs."""
import argparse,json,hashlib,urllib.parse,subprocess
from pathlib import Path
from digest_stream import digest_stream
import numpy as np
import tifffile as tif

def fetch(root,platform):
    root.mkdir(exist_ok=True,parents=True)
    for r in json.loads(Path(__file__).with_name("sources.json").read_text(encoding="utf-8-sig")):
        if not r["key"].startswith(platform): continue
        p=root/r["key"]
        if not p.exists():
            url="https://zenodo.org/records/21892721/files/"+urllib.parse.quote(p.name)+"?download=1"
            subprocess.run(["curl","-fLsS","--retry","3",url,"-o",str(p)+".part"],check=True)
            Path(str(p)+".part").replace(p)
        if p.stat().st_size!=r["size"] or "md5:"+digest_stream(p.open("rb"),"md5").hexdigest()!=r["checksum"]:
            raise ValueError(f"Remove the incomplete file and retry: {p}")

def comet(src,dst):
    fetch(src,"Lunaphore")
    dst.mkdir(exist_ok=False,parents=True)
    for k in ("22","58","93"):
        with tif.TiffFile(src/f"Lunaphore-Breast Cancer_NS{k}.tif") as t:
            labels=t.imagej_metadata["Labels"]
            for i,name in [(0,"DAPI"),(15,"CD45"),(17,"CK"),(18,"E-cadherin")]:
                if labels[i].split()[0]!=name:raise ValueError(labels)
            x=t.asarray()
            np.savez(dst/f"NS{k}.npz",nuclear=x[0],CD45=x[15],zero=np.zeros_like(x[0]),CK=x[17],ECAD=x[18])
def melanoma(src,dst):
    fetch(src,"MIBI-Melanoma")
    dst.mkdir(exist_ok=False,parents=True)
    for k in ("01","02","03"):
        with tif.TiffFile(src/f"MIBI-Melanoma_MM-{k}.tiff") as t:
            labels=[json.loads(p.description)["channel.target"] for p in t.pages]
            if t.series[0].shape!=(29,1024,1024) or labels[13]!="dsDNA" or labels[8]!="CD45":
                raise ValueError(labels)
            np.savez(dst/f"MM{k}.npz",nuclear=t.pages[13].asarray(),CD45=t.pages[8].asarray())

if __name__=="__main__":
    c=argparse.ArgumentParser(description=__doc__)
    c.add_argument("src",type=Path)
    c.add_argument("dst",type=Path)
    c.add_argument("--melanoma",action="store_true")
    a=c.parse_args()
    (melanoma if a.melanoma else comet)(a.src,a.dst)
