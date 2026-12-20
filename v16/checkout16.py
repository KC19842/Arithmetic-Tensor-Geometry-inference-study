"""Assemble the V15 file set from a repository checkout without network access."""
from hashlib import sha256
from io import BytesIO
from pathlib import Path
from zipfile import ZipFile

MANIFEST="0d6449cd9ea3d49a41fe96927d87734436d3d1cba8e4846ee375661f9e4612ea"
ROOT=Path(__file__).resolve().parent


def previous():
    """The previous root documents changed. All other V15 files remain in place."""
    with ZipFile(ROOT/"previous.zip") as old:
        kept={name:old.read(name) for name in ("README.md","VERSIONS.md","SHA256SUMS.txt")}
    m=kept["SHA256SUMS.txt"]
    if sha256(m).hexdigest()!=MANIFEST:
        raise ValueError("V15 manifest mismatch")
    data=BytesIO()
    prefix="atg-inference-study/"
    with ZipFile(data,"w") as archive:
        archive.writestr(prefix+"SHA256SUMS.txt",m)
        for line in m.decode("utf8").splitlines():
            h,name=line.split("  ",1)
            f=(ROOT.parent/name).resolve()
            if ROOT.parent not in f.parents or f.relative_to(ROOT.parent).as_posix()!=name:
                raise ValueError(name)
            payload=kept[name] if name in kept else f.read_bytes()
            if sha256(payload).hexdigest()!=h:
                raise ValueError(("V15 file mismatch",name))
            archive.writestr(prefix+name,payload)
    data.seek(0)
    return ZipFile(data)


def results(reference):
    for f in sorted(reference.iterdir()):
        if f.suffix in (".csv",".json"):
            yield f.name,f.read_bytes()
        elif f.suffix==".zip":
            with ZipFile(f) as archive:
                if archive.namelist()!=[f.stem] or not f.stem.endswith(".csv"):
                    raise ValueError(f.name)
                yield f.stem,archive.read(f.stem)
