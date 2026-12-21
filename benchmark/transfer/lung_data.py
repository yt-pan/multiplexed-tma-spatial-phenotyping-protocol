"""Read only MSKCC images and XMLs from the eight TwI ZIPs using public HTTPS byte ranges."""
from pathlib import Path
import time,json,io,zipfile,hashlib,sys,urllib.request as u,csv
from xml.etree import ElementTree as et
PARTS=[21644817,21643924,21646335,21648086,21651695,21652253,21652661,21652772]
def request(url,lo=None,hi=None):
    for k in range(6):
        try:
            req=u.Request(url,headers={} if lo is None else {'Range':f'bytes={lo}-{hi}'})
            with u.urlopen(req,timeout=120) as h:
                if lo is not None and not h.headers.get('content-range','').startswith(f'bytes {lo}-{hi}/'):
                    raise ValueError(h.status)
                x=h.read()
                if lo is not None and len(x)!=hi-lo+1:raise ValueError('incomplete range')
                return x
        except Exception:
            if k==5:raise
            time.sleep(2**(k+1))
class Reader:
    def __init__(self,f):
        self.url=f['links']['self']
        self.n=f['size'];self.pos=0;self.tmp=b'';self.start=0
        self.tail=request(self.url,self.n-2**18,self.n-1)
    def seekable(self):return True
    def tell(self):return self.pos
    def seek(self,i,whence=0):
        self.pos=[0,self.pos,self.n][whence]+i
        return self.pos
    def read(self,n=-1):
        p=self.pos;end=self.n if n<0 else min(p+n,self.n);self.pos=end
        if p>=end:return b''
        t=self.n-len(self.tail)
        if p>=t:return self.tail[p-t:end-t]
        if p<self.start or end>self.start+len(self.tmp):
            self.tmp=request(self.url,p,min(self.n,max(p+2048,end))-1)
            self.start=p
        return self.tmp[p-self.start:end-self.start]

def meta():
    raw=request('https://zenodo.org/api/records/21649203/files/information.xlsx/content')
    if hashlib.md5(raw).hexdigest()!='4f8a5b43c047e0abe43cd27614b88bf6':raise ValueError('metadata changed')
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        ss=[''.join(e.itertext()) for e in et.fromstring(z.read('xl/sharedStrings.xml'))]
        rows=[[ss[int(c.findtext('{*}v'))] if c.get('t')=='s' else c.findtext('{*}v') for c in row] for row in et.fromstring(z.read('xl/worksheets/sheet1.xml')).findall('.//{*}row')]
    names=[r[3] for r in rows if r[:3]==['mskcc','pdl1','lung'] and r[4]=='CC-BY 4.0']
    assert len(set(names))==len(names)==32
    return names

def validate_cache(folder):
    import zlib
    manifest = Path(__file__).resolve().parents[1]/"results/validation_primary/twi_lung/lung_files.csv"
    with manifest.open() as stream:
        entries=list(csv.DictReader(stream))
    if len(entries)!=64 or len(set(row["file"] for row in entries))!=64:
        raise ValueError("Invalid lung manifest")
    for row in entries:
        f=folder/row["file"]
        h=hashlib.sha256()
        crc=0
        with f.open("rb") as stream:
            for part in iter(lambda:stream.read(2**20),b""):
                h.update(part)
                crc=zlib.crc32(part,crc)
        if h.hexdigest()!=row["sha256"] or crc!=int(row["crc"],16) or f.stat().st_size!=int(row["size"]):
            raise ValueError(f"Unexpected lung data: {f}")
    index=folder/"lung_files.csv"
    if not index.exists():
        index.write_bytes(manifest.read_bytes())
    elif sorted(index.read_text().splitlines())!=sorted(manifest.read_text().splitlines()):
        raise ValueError("The local lung file index differs from the published one")
    print("32 images and 32 annotations verified.")

def collect(folder,only_index=False):
    ref=Path(__file__).resolve().parents[1]/"results/validation_primary/twi_lung/lung_files.csv"
    if not only_index and all((folder/r["file"]).is_file() for r in csv.DictReader(ref.read_text().splitlines())):
        return validate_cache(folder)
    folder.mkdir(parents=True,exist_ok=True)
    ids=meta();members=[]
    for rid in PARTS:
        data=json.loads(request(f'https://zenodo.org/api/records/{rid}'))
        for file in data['files']:
            if not file['key'].lower().endswith('.zip'):continue
            with zipfile.ZipFile(Reader(file)) as z:
                targets=[f for f in z.infolist() if Path(f.filename).stem in ids and Path(f.filename).suffix in ['.tif','.xml']]
                print(rid,len(targets),sum(f.file_size for f in targets),[f.filename for f in targets[:2]],flush=True)
                if not targets:print(z.namelist()[:3],flush=True)
                for f in targets:
                    p=folder/Path(f.filename).name
                    if not only_index:
                        if p.exists():
                            import zlib
                            x=p.read_bytes()
                            if zlib.crc32(x)!=f.CRC:raise ValueError(p)
                        else:
                            x=z.read(f)
                            p.write_bytes(x)
                        members.append(dict(file=p.name,record=rid,member=f.filename,crc=f'{f.CRC:08x}',size=len(x),sha256=hashlib.sha256(x).hexdigest()))
                        print(p.name,flush=True)
    if not only_index:
        assert sorted(r['file'] for r in members)==sorted(k+suffix for k in ids for suffix in ['.tif','.xml'])
        with (folder/'lung_files.csv').open('w',newline='') as fp:
            writer=csv.DictWriter(fp,fieldnames=list(members[0]))
            writer.writeheader()
            writer.writerows(members)
        validate_cache(folder)
if __name__=='__main__':collect(Path(sys.argv[1]),'--index' in sys.argv)
