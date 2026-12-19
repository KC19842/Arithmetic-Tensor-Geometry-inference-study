"""Replay the released evidence without CUDA. No download or modification of the checkout."""
import argparse
from hashlib import sha256
from pathlib import Path
import csv
import shutil
import subprocess
import sys
import tempfile
import zipfile

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
EVIDENCE=HERE/"evidence"
BASE_MANIFEST="922f75e5f20e2fe422d43a66cf9e3ebf160d1965209555e8fcf4dd93bcd33db5"


def require(value,*what):
    if not value:
        raise ValueError(what)


def digest(f):
    return sha256(f.read_bytes()).hexdigest()


def checked(root,name):
    path=(root/name).resolve()
    require(root.resolve() in path.parents and path.relative_to(root.resolve()).as_posix()==name,name)
    return path


def verify(root):
    files={}
    for line in (root/"SHA256SUMS.txt").read_text(encoding="utf8").splitlines():
        h,name=line.split("  ",1)
        path=checked(root,name)
        require(name not in files and digest(path)==h,name,"expect exact bytes including line endings")
        files[name]=h
    return files


def assemble(work):
    verified=verify(ROOT)
    require("v15/evidence/index.csv" in verified)
    old=work/"v14"
    new=work/"v15"
    work.mkdir(exist_ok=False,parents=True)
    for path in verified:
        if path.startswith("v15/") and not path.startswith("v15/evidence/"):
            target=work/path
            target.parent.mkdir(parents=True,exist_ok=True)
            shutil.copyfile(ROOT/path,target)
    collection={}
    with (EVIDENCE/"index.csv").open(encoding="utf8",newline="") as stream:
        for r in csv.DictReader(stream):
            collection.setdefault(r["archive"],{})[r["path"]]=r
    for name,expected in collection.items():
        require("v15/evidence/"+name in verified)
        with zipfile.ZipFile(checked(EVIDENCE,name)) as data:
            require(sorted(data.namelist())==sorted(expected))
            for item in data.infolist():
                row=expected[item.filename]
                target=checked(work,item.filename)
                require(not target.exists() and item.file_size==int(row["bytes"]))
                target.parent.mkdir(parents=True,exist_ok=True)
                payload=data.read(item)
                require(sha256(payload).hexdigest()==row["sha256"])
                target.write_bytes(payload)
    require(digest(old/"SHA256SUMS.txt")==BASE_MANIFEST)
    for line in (old/"SHA256SUMS.txt").read_text(encoding="utf8").splitlines():
        h,name=line.split("  ",1)
        target=checked(old,name)
        if not target.exists():
            require(verified.get(name)==h,name)
            target.parent.mkdir(parents=True,exist_ok=True)
            shutil.copyfile(ROOT/name,target)
    require(len(verify(old))==781)
    print("Reconstructed 782 V14 files and",sum(len(e) for e in collection.values())-3,
          "V15 evidence files",flush=True)
    return new


def replay(work,mode):
    new=assemble(work)
    if mode=="extract":
        print("Ready in",new,flush=True)
        return
    steps=[["pin.py"],["triangle.py"],["filter15.py"]]
    if mode!="math":
        steps.append(["retrospective.py"])
        steps.append(["report15.py"]+(["--quick"] if mode=="quick" else []))
        steps.extend([["independent15.py"],["selector.py"],["figures.py"]])
    if mode in ("full","math"):
        steps.append(["fresh_filter.py"])
    for command in steps:
        print("Checking"," ".join(command),flush=True)
        subprocess.run([sys.executable,"-B",*command],cwd=new,check=True)
    print("V15 offline replay passed",mode,flush=True)


if __name__=="__main__":
    require(__debug__,"Run without -O")
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--mode",choices=("full","quick","math"),default="full")
    ap.add_argument("--extract",type=Path,help="Only reconstruct the complete data and code in a new directory.")
    args=ap.parse_args()
    if args.extract:
        replay(args.extract.resolve(),"extract")
    else:
        with tempfile.TemporaryDirectory() as folder:
            replay(Path(folder)/"study",args.mode)
