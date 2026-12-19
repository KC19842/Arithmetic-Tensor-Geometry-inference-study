"""Local study helpers. All evidence paths are relative to the preserved V14 copy."""
from pathlib import Path
import csv
import gzip
import hashlib
import json
import os
import sys

HERE=Path(__file__).resolve().parent
BASE=HERE.parent/"v14"
MODEL=BASE/"scores/results/model.npz"
sys.path[1:1]=[str(BASE/"planning"),str(BASE/"phase2")]
NAMES="packed g64 g256 two_near two_far memo_near memo_far tile8 tile32 tile64".split()
ALL=["byte"]+NAMES
SIMPLE=["g64","packed","g256"]


def require(cond,*msg):
    if not cond:
        raise ValueError(msg)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def digest(path):
    return sha(Path(path).read_bytes())


def check_base():
    manifest=BASE/"SHA256SUMS.txt"
    require(digest(manifest)=="922f75e5f20e2fe422d43a66cf9e3ebf160d1965209555e8fcf4dd93bcd33db5","V14 manifest")
    seen={"SHA256SUMS.txt"}
    for line in manifest.read_text(encoding="utf8").splitlines():
        value,name=line.split("  ",1)
        require(name not in seen and digest(BASE/name)==value,name)
        seen.add(name)
    require(len(seen)==782)
    return len(seen)


def unique(seq,key):
    out={}
    for r in seq:
        k=key(r)
        require(k not in out,"duplicate key",k)
        out[k]=r
    return out


def rows(path):
    return list(iterrows(path))


def iterrows(path):
    op=gzip.open if str(path).endswith(".gz") else open
    with op(path,"rt",encoding="utf8",newline="") as stream:
        yield from csv.DictReader(stream)


def save(path,data):
    path.parent.mkdir(exist_ok=True,parents=True)
    with path.open("w",encoding="utf8",newline="") as stream:
        w=csv.DictWriter(stream,fieldnames=list(data[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(data)


def record(path,obj):
    path.parent.mkdir(exist_ok=True,parents=True)
    path.write_text(json.dumps(obj,ensure_ascii=False,allow_nan=False,indent=2,sort_keys=True)+"\n",encoding="utf8",newline="\n")


def read(path):
    return json.loads(path.read_text(encoding="utf8"))


def hash_obj(obj):
    return sha(json.dumps(obj,ensure_ascii=True,allow_nan=False,sort_keys=True,separators=(",",":")).encode())


def use_temp(export,old):
    import tempfile
    with tempfile.TemporaryDirectory() as d:
        root=Path(d)
        export(root)
        new={f.relative_to(root):digest(f) for f in root.rglob("*") if f.is_file()}
        prev={f.relative_to(old):digest(f) for f in old.rglob("*") if f.is_file()}
        require(new==prev,[str(k) for k in set(new)|set(prev) if new.get(k)!=prev.get(k)])
        print("Verified",len(new),"files for",old.name,flush=True)


def compare_or_write(export,old):
    import argparse
    ap=argparse.ArgumentParser()
    ap.add_argument("--out",type=Path,help="Write into a fresh directory instead of verifying")
    args=ap.parse_args()
    if args.out:
        args.out.mkdir(parents=True,exist_ok=False)
        export(args.out)
    else:
        use_temp(export,old)
