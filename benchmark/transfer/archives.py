"""Check original Zenodo files end to end. Do not unpack a damaged source into a result."""
import csv,gzip,hashlib,json,sys,tarfile
from pathlib import Path
from acquire import FILES
def file_digest(path,algorithm):
    digest=hashlib.new(algorithm)
    with path.open('rb') as stream:
        for block in iter(lambda:stream.read(2**20),b''):digest.update(block)
    return digest.hexdigest()
def audit(key,source,out):
    _,name,size,md5=FILES[key]
    path=source/name
    out.mkdir(parents=True,exist_ok=True)
    with path.open('rb') as f:
        digest=file_digest(path,'md5')
    if digest!=md5 or path.stat().st_size!=size:raise RuntimeError('Incorrect transfer')
    print('Provider MD5 verified',digest,flush=True)
    report=dict(archive=name,size=size,md5=digest,complete=False)
    last=None
    members=[]
    try:
        with gzip.open(path,'rb') as gz:
            with tarfile.open(fileobj=gz,mode='r|',bufsize=2**20) as t:
                for member in t:
                    if not member.isfile():continue
                    last=member.name
                    h=hashlib.sha256();n=0
                    stream=t.extractfile(member)
                    while True:
                        buf=stream.read(2**20)
                        if not buf:break
                        n+=len(buf);h.update(buf)
                    if n!=member.size:raise EOFError('Incomplete member')
                    members.append(dict(name=last,size=n,sha256=h.hexdigest()))
                    if key=='qual' or len(members)%200==0:print(len(members),last,n,flush=True)
                    last=None
            while gz.read(2**20):pass
        report['complete']=True
    except (EOFError,tarfile.TarError,gzip.BadGzipFile) as err:
        report.update(interrupted_member=last,error_type=type(err).__name__,message=str(err))
    report.update(members_read=len(members))
    if key=='immune':
        if not report['complete']:raise ValueError(report)
        with (out.parent/'immune'/'tiles.csv').open() as f:tiles=list(csv.DictReader(f))
        hashes={entry['name']:entry['sha256'] for entry in members}
        for row in tiles:
            n='/'.join(['tilecache',row['dataset'],row['slide'],row['origin'],'components.tiff'])
            assert hashes[n]==row['sha256'],n
        assert len(tiles)==108
        report['matched_validation_files']=len(tiles)
    with (out/f'{key}_members.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=['name','size','sha256'])
        writer.writeheader();writer.writerows(members)
    (out/f'{key}.json').write_text(json.dumps(report,indent=2))
    print(report)
if __name__=='__main__':audit(sys.argv[1],Path(sys.argv[2]),Path(sys.argv[3]))
