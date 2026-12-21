"""Download only pilot inputs to an external directory. No credentials or redistribution."""
from pathlib import Path
import sys, urllib.request, hashlib,shutil
def file_digest(path,algorithm):
    digest=hashlib.new(algorithm)
    with path.open('rb') as stream:
        for block in iter(lambda:stream.read(2**20),b''):digest.update(block)
    return digest.hexdigest()
d=Path(sys.argv[1]); d.mkdir(parents=True,exist_ok=True)
gold='https://huggingface.co/datasets/JLrumberger/Pan-Multiplex-Gold-Standard/resolve/0cad0b3231c190695ae8424fdef57d74ee0e7026/'
twi='https://huggingface.co/datasets/computational-pathology-group/tissues-with-issues/resolve/8605174ab3bd8cfb5fc9c669918facf867dd1665/radboudumc-dataset/'
imm='https://zenodo.org/api/records/15046015/files/'
public=twi.replace('radboudumc-dataset/','public-datasets/')
for name,url,expected in [
 ('3756068.tif',public+'slides/3756068.tif','9efbc4b6bc7ddae18e6ce017f9040b435ca999613fd674a3a3fa56a69b5b35f2'),
 ('3756068.geojson',public+'geojsons/3756068.geojson','acf5aac1cb4923c7a05399632dd548c032c15ac06c2c51b1118900e946570fac'),
 ('gold.zip',gold+'gold_standard_labelled.zip','cabad1337f2ff78b7ffc7cf1d841c5928f1176727faaa6cf520e0f0bea5df387'),
 ('annotations_train.json.gz',imm+'annotations_train.json.gz/content','d8511525463f43316ebf4f95b77427f9'),
 ('annotations_val.json.gz',imm+'annotations_val.json.gz/content','df0b816d99bfabc4468bf3d7d238628b'),
 ('hhg.tif',twi+'slides/LTB041_III-1%20overview.tif','629611d4e20a694a7b0c205865140488eb007d5fcd795d855d328491c8b0d8da'),
 ('hhg.geojson',twi+'geojsons/LTB041_III-1%20overview.geojson','9adefc9e2a81ccbe007e4f6830a17877ddf1dc019504351667b3a2cc8abee9be')]:
    if '--immunet-only' in sys.argv and not name.startswith('annotations_'):
        continue
    path=d/name
    tmp=d/(name+'.part')
    algorithm='md5' if len(expected)==32 else 'sha256'
    def verify(p):
        if file_digest(p,algorithm)!=expected:raise ValueError('Checksum mismatch '+str(p))
    if not path.exists():
        with urllib.request.urlopen(url,timeout=120) as r,tmp.open('wb') as f:
            shutil.copyfileobj(r,f,2**20)
        verify(tmp)
        tmp.replace(path)
    verify(path)
    print('Verified',name)
