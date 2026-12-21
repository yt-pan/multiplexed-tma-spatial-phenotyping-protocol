"""Exercise the real Step 1 reader on the Core03 source and verify the bundled crop."""
import argparse, hashlib, json, subprocess, sys
from pathlib import Path
from digest_stream import digest_stream
import xml.etree.ElementTree as ET
import numpy as np
import tifffile

ROOT=Path(__file__).resolve().parents[1]
EX=ROOT/"examples/core03"

def read(path):
    with tifffile.TiffFile(path) as f:
        pixels=ET.fromstring(f.ome_metadata).find(".//{*}Pixels")
        spec={k:v for k,v in pixels.attrib.items() if k.startswith(("PhysicalSize","Size")) or k=="Type"}
        names=[c.get("Name") for c in pixels.findall("{*}Channel")]
        return spec,names,f.series[0].asarray()

if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("source",type=Path)
    cli.add_argument("output",type=Path)
    args=cli.parse_args()
    with args.source.open("rb") as f:
        if digest_stream(f,"sha256").hexdigest()!=json.loads((EX/"download.json").read_text())["sha256"]:
            raise ValueError("Use the original Core03 OME-TIFF")
    if args.output.exists():raise FileExistsError("Choose a new output directory")
    subprocess.run([sys.executable,ROOT/"scripts/step01_dearray/scripts/dearray_pyometiff_v2.py",
                    "--slide_image_path",args.source,"--dearray_coor_csv_path",ROOT/"benchmark/DUCHINI2026.csv",
                    "--core","core03crop","--output_dir",args.output,"--n_workers","1"],check=True)
    a,n,x=read(args.output/"DUCHINI2026/DUCHINI2026_core03crop.tiff")
    b,m,y=read(EX/"crop.ome.tif")
    if a!=b or n!=m or len(n)!=16 or x.shape!=(16,960,960):raise ValueError("Metadata mismatch")
    np.testing.assert_array_equal(x,y,strict=True)
    print("Step 1 verified: 16 planes, channel names, pixel calibration and all 14745600 values agree.")
