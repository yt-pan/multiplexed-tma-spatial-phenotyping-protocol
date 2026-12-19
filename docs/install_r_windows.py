"""Restore the tested R 4.4.1 packages into a fresh Windows user library."""
import argparse,csv,hashlib,os,subprocess,zipfile,shutil,sys,time
from pathlib import Path
from urllib.request import Request,urlopen
base=Path(__file__).resolve().parent
p=argparse.ArgumentParser(description=__doc__)
p.add_argument("library",type=Path)
p.add_argument("--cache",type=Path,default=Path("r-downloads"))
p.add_argument("--rscript",default="Rscript")
a=p.parse_args()
lib=a.library.resolve()
cache=a.cache.resolve()
if sys.platform!="win32":p.error("Windows x64 R 4.4.1 binary packages only")
if lib.exists():p.error("Use a new library folder")
cache.mkdir(parents=True,exist_ok=True)
env=dict(os.environ,R_LIBS_USER=lib.as_posix(),R_LIBS_SITE="",R_LIBS="")
def r(expr,*args):
    subprocess.run([a.rscript,"--vanilla","-e",expr,*args],env=env,check=True)
r("stopifnot(as.character(getRversion())=='4.4.1',.Machine$sizeof.pointer==8)")
with (base/"R-sources.csv").open() as f:entries=list(csv.DictReader(f))
def digest(path):
    with path.open('rb') as f:return hashlib.file_digest(f,"sha256").hexdigest()
for e in entries:
    path=cache/e["file"]
    if not path.exists():
        part=path.with_suffix(".part")
        for i in range(4):
            try:
                print("Fetching",path.name,flush=True)
                with urlopen(Request(e["url"],headers={"User-Agent":"COMET-TMA/1.0"}),timeout=120) as x,part.open("wb") as d:
                    shutil.copyfileobj(x,d)
                if digest(part)!=e['sha256']:raise ValueError(f"SHA-256 mismatch {path.name}")
                part.replace(path)
                break
            except OSError:
                if i==3:raise
                time.sleep(3*(i+1))
    if digest(path)!=e['sha256']:raise ValueError(f"SHA-256 mismatch {path.name}")
lib.mkdir(parents=True)
for e in entries:
    path=cache/e["file"]
    with zipfile.ZipFile(path) as z:
        if path.name.startswith("CELESTA_"):
            src=cache/z.namelist()[0].split("/")[0]
            if src.exists():raise FileExistsError(f"Move the previous CELESTA source directory {src} before reinstalling")
            z.extractall(cache)
        else:z.extractall(lib)
r("""args <- commandArgs(TRUE)
.libPaths(c(args[1],.Library))
install.packages(args[2],repos=NULL,lib=args[1],type='source',INSTALL_opts='--no-multiarch')""",lib.as_posix(),src.as_posix())
r("""a <- commandArgs(TRUE)
.libPaths(c(a[1],.Library))
d <- read.csv(a[2],stringsAsFactors=FALSE)
for (i in seq_len(nrow(d))) {
  actual <- packageDescription(d$Package[i])$Version
  if (!identical(actual,d$Version[i])) stop(d$Package[i],' got ',actual,' wanted ',d$Version[i])
}
for(pkg in c('CELESTA','Rmixmod','spdep','ggplot2','reshape2','zeallot')) library(pkg,character.only=TRUE)
print(sessionInfo())""",lib.as_posix(),(base/"R-packages.csv").as_posix())
print("Verified package versions. Set R_LIBS_USER to",lib.as_posix())
