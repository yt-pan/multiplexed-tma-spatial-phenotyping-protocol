"""Resumable, digest-verified download of two original Zenodo archives."""
from pathlib import Path
import hashlib,time,urllib.request,sys,concurrent.futures
FILES={'immune':('15046015','tilecache.tar.gz',14946792596,'e85d4915f16e4ed6235f70de2512cbdd'),
       'qual':('12699470','Lunaphore_dataset.tar.gz',12485349376,'733c12420230f68c81e02925c8b809a1')}
def file_digest(path,algorithm):
    digest=hashlib.new(algorithm)
    with path.open('rb') as stream:
        for block in iter(lambda:stream.read(2**20),b''):digest.update(block)
    return digest.hexdigest()
def download(name,folder,jobs=2):
    rid,fn,size,md5=FILES[name]
    dest=folder/fn
    folder.mkdir(parents=True,exist_ok=True)
    if dest.exists():
        with dest.open('rb') as stream:
            if file_digest(dest,'md5')!=md5:raise ValueError('Existing file differs')
        return dest
    block=64*1024**2
    url=f'https://zenodo.org/api/records/{rid}/files/{fn}/content'
    part=folder/(fn+'.part')
    journal=folder/(fn+'.ranges')
    if not part.exists():
        with part.open('xb') as out:out.truncate(size)
        journal.write_text('')
    done=set(map(int,journal.read_text().split()))
    def fetch(i):
        lo=i*block;hi=min(size,lo+block)-1
        if i in done:return i
        for k in range(12):
            try:
                with urllib.request.urlopen(urllib.request.Request(url,headers={'Range':f'bytes={lo}-{hi}'}),timeout=90) as resp,part.open('r+b') as out:
                    if resp.headers.get('Content-Range')!=f'bytes {lo}-{hi}/{size}':raise ValueError(resp.headers.get('Content-Range'))
                    out.seek(lo)
                    while out.tell()<=hi:
                        buf=resp.read(min(2**20,hi+1-out.tell()))
                        if not buf:raise EOFError('short response')
                        out.write(buf)
                return i
            except Exception as e:
                print('retry',i,str(e)[:150],flush=True)
                if k>=11:raise
                time.sleep(min(90,2**k))
    with concurrent.futures.ThreadPoolExecutor(jobs) as pool:
        todo=[i for i in range((size+block-1)//block) if i not in done]
        futures=[pool.submit(fetch,i) for i in todo]
        for result in concurrent.futures.as_completed(futures):
            i=result.result()
            with journal.open('a') as j:print(i,file=j)
            done.add(i)
            print(time.strftime('%H:%M:%S'),len(done),'blocks',i,flush=True)
    with part.open('rb') as f:
        if file_digest(part,'md5')!=md5:raise ValueError("Invalid MD5. Rebuild in a fresh folder.")
    part.rename(dest)
    print('MD5 OK',dest,flush=True)
    return dest
if __name__=='__main__':download(sys.argv[1],Path(sys.argv[2]),int(sys.argv[3]) if len(sys.argv)>3 else 2)
