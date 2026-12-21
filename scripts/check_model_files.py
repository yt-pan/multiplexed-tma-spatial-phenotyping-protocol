"""Check the model files used for the published comparisons after first inference."""
import argparse
import hashlib
import json
from pathlib import Path

home = Path.home()
root = home / '.cache/comet-tma/envs'
registry = json.loads((Path(__file__).resolve().parents[1] / 'docs/segmentation_methods.json').read_text())['methods']
keras = home / '.keras/models/StarDist2D/2D_versatile_fluo'
files = {
    'cellsam': [home / '.deepcell/models/cellsam_v1.2/cellsam_general.pt'],
    'cellpose_sam': [home / '.cellpose/models/cpsam'],
    'cellpose': [home / '.cellpose/models/cyto3'],
    'stardist': [keras / 'weights_best.h5', keras / 'thresholds.json'],
    'mediar': [root / 'mediar-source/weights' / name for name in ('main_model.pth', 'sub_model.pth')],
    'instanseg': [root / 'instanseg/lib/python3.10/site-packages/instanseg/bioimageio_models' / registry['instanseg']['checkpoint']],
}

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('methods', nargs='*', help='Method names separated by spaces. Default: all six models.')
    args = parser.parse_args()
    for model in args.methods or files:
        if model not in files:
            parser.error('Choose from ' + ', '.join(files))
        for path in files[model]:
            key = 'thresholds_sha256' if path.name == 'thresholds.json' else 'checkpoint_sha256'
            expected = registry[model][key]
            if isinstance(expected, dict):
                expected = expected[path.name]
            if not path.is_file():
                raise SystemExit(f'Missing {path}. Check the installation and first inference for {model}.')
            digest = hashlib.sha256()
            with path.open('rb') as f:
                for buf in iter(lambda: f.read(2**20), b''):
                    digest.update(buf)
            if digest.hexdigest() != expected:
                raise SystemExit(f'Unexpected SHA-256 for {path}: {digest.hexdigest()}')
            print(model, path.name, 'OK')

if __name__ == '__main__':
    main()
