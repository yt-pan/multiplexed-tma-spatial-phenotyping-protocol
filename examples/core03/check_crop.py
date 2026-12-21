"""Check the two alternative ways to run the Core03 watershed example."""
import sys, json
from pathlib import Path
import numpy as np
import pandas as pd
import tifffile
ref=Path(__file__).resolve().parents[2]/'benchmark/results/validation_primary/core03_crop/fullmarker_watershed'
for arg in sys.argv[1:]:
    root=Path(arg)
    for label,val in json.loads((ref/'summary.json').read_text()).items():
        if label!='timings' and json.loads((root/'summary.json').read_text())[label]!=val:
            raise ValueError(f"Summary mismatch: {label}")
    for path in ['07_features/singlecell_top_50_mean.csv','08_qc/filtered_singlecell.csv','09_prepared/celesta_input.csv',
        '10_celesta/celesta_cell_assignments.csv','11_export/scope_input.csv','spatial_phenotypes.csv']:
        pd.testing.assert_frame_equal(pd.read_csv(root/path),pd.read_csv(ref/path.replace('/','__')),check_like=True,rtol=1e-8,atol=1e-8)
    print(f"{arg}: six tables and all summary values agree")
if len(sys.argv)>2:
    for path in ('02_tissue/DUCHINI2026/DUCHINI2026_core03crop.tiff','04_cells/watershed/DUCHINI2026_core03crop_watershed_cell_mask.tiff'):
        a=tifffile.imread(Path(sys.argv[1])/path)
        for other in sys.argv[2:]:
            np.testing.assert_array_equal(a,tifffile.imread(Path(other)/path))
    print("Tissue and cell labels match pixel for pixel")
