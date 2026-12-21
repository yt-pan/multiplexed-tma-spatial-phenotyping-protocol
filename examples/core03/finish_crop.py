"""Run the same geometric and spatial checks after the manual watershed tutorial."""
import argparse
from pathlib import Path
import json, subprocess, sys
from replay import verify, EXAMPLE, ROOT

def finish(out, method):
    sample = 'DUCHINI2026'
    name = sample + '_core03crop'
    inputs = out/'01_input'/sample
    labels = out/'04_cells'/method
    if not (labels/(name+'_'+method+'_cell_mask.tiff')).is_file():
        raise FileNotFoundError("Check the Step 4 path and method name.")
    subprocess.run(['bash', ROOT/'scripts/step04_segmentation_benchmark/run_step04_segmentation_benchmark.sh',
        '--file_pattern', '*_cell_mask.tiff', '--mask_dir', f'{method}={labels}', '--image_dir', inputs, '--output_dir',out/'04_qc'],check=True)
    verify(out, (inputs, out/'02_tissue'/sample, labels, out/'05_merged'/sample,
            out/'07_features', out/'08_qc', out/'09_prepared', out/'10_celesta'), name+'.tiff',
            name, json.loads((EXAMPLE/'panel.json').read_text()),False,
            {'06':{'status':'skipped, no calibrated pairs'}},method)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('output',type=Path)
    p.add_argument('--method', default='watershed')
    args=p.parse_args()
    finish(args.output.resolve(),args.method)
