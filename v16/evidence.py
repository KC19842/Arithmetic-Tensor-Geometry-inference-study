"""Read, verify and unpack the exact V15 evidence. The fast analysis uses only the stdlib."""
from pathlib import Path
from hashlib import sha256
from zipfile import ZipFile
from io import BytesIO, StringIO
from tempfile import TemporaryDirectory
import csv
import json
import subprocess
import sys

ROOT=Path(__file__).resolve().parent
ARCHIVE="ATG-inference-v15.zip"
BASE="78fe805bc1948164f6ecad6a99b9de331b6c80e8939d355c14cda9917df9cf0f"
CHECKOUT="93a100bd2ea01b7ec0bcea56fa9c8bea5b7af36e"
SHA_MANIFEST="3e587a3ce60362d15a394ff738722e132ddb68ec"
PREFIX="atg-inference-study/"


def require(x,*why):
    if not x:
        raise ValueError(why)


def digest(p):
    return sha256(p.read_bytes()).hexdigest()


def write(path,rows,keys=None):
    rows=list(rows)
    require(rows or keys,path)
    path.parent.mkdir(parents=True,exist_ok=True)
    with path.open("w",encoding="utf8",newline="") as f:
        w=csv.DictWriter(f,fieldnames=keys or list(rows[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def dump(path,obj):
    path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(obj,sort_keys=True,indent=2,ensure_ascii=False,allow_nan=False)+"\n",
                    encoding="utf8",newline="\n")


def index(records,*fields):
    out={}
    for r in records:
        k=tuple(r[x] for x in fields)
        if len(k)==1:
            k=k[0]
        require(k not in out,"repeated key",k)
        out[k]=r
    return out


class Source:
    def __init__(self,archive=None):
        if archive:
            self.path=Path(archive)
            require(digest(self.path)==BASE,"Expected the verified V15 ZIP",BASE)
            self.archive=ZipFile(self.path)
        else:
            from checkout16 import previous
            self.path=None
            self.archive=previous()
        m=self.archive.read(PREFIX+"SHA256SUMS.txt")
        from hashlib import sha1
        require(sha1(b"blob %d\0"%len(m)+m).hexdigest()==SHA_MANIFEST)
        manifest=[s.split("  ",1) for s in m.decode("utf8").splitlines()]
        require(len(manifest)==874)
        self.hashes={k:h for h,k in manifest}
        require(len(self.hashes)==874 and sorted(self.archive.namelist())==
                sorted(PREFIX+k for k in [*self.hashes,"SHA256SUMS.txt"]))
        for name,h in self.hashes.items():
            require(sha256(self.archive.read(PREFIX+name)).hexdigest()==h,name)
        self.packed=index(self.csv("v15/evidence/index.csv"),"path")
        require(len(self.packed)==487)

    def read(self,name):
        if name in self.hashes:
            return self.archive.read(PREFIX+name)
        r=self.packed[name]
        with ZipFile(BytesIO(self.archive.read(PREFIX+"v15/evidence/"+r["archive"]))) as z:
            b=z.read(name)
        require(len(b)==int(r["bytes"]) and sha256(b).hexdigest()==r["sha256"],name)
        return b

    def csv(self,path):
        return list(csv.DictReader(StringIO(self.read(path).decode("utf8"))))

    def result(self,name):
        return self.csv("v15/results/"+name+".csv")

    def baseline(self):
        """Run the published checks in a temporary copy. No GPU code is called."""
        with TemporaryDirectory() as d:
            self.archive.extractall(d)
            repo=Path(d)/PREFIX
            siblings=Path(d)/"replay"
            subprocess.run([sys.executable,"-B","v15/run.py","--extract",str(siblings)],cwd=repo,check=True)
            for step in ("pin","triangle","filter15","fresh_filter","independent15","selector"):
                subprocess.run([sys.executable,"-B",step+".py"],cwd=siblings/"v15",check=True,stdout=subprocess.PIPE)
                print("Verified original",step,flush=True)
