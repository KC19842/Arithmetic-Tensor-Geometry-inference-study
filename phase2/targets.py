"""Offline cross-target compiler study. No foreign GPU runtime is simulated."""
import argparse
import json
import re
from pathlib import Path
from tempfile import TemporaryDirectory
from cases import ROOT, save_csv, read, MENU


def source(planning=False,fold=False):
    code=(ROOT/"scores/score.cu").read_bytes()
    if planning:
        code+=b"\n"+(ROOT/"planning/variants.cu").read_bytes()
    if fold:
        code+=b"\n"+(ROOT/"packing/symmetric.cu").read_bytes()
    return code


def compile_one(nv,code,sm,h):
    from device import C, P, ref, ok
    prog=P()
    ok(nv.nvrtcCreateProgram(ref(prog),code,b"phase2.cu",0,None,None))
    try:
        args=[f"--gpu-architecture=sm_{sm}".encode(),f"-DDEPTH={h}".encode(),b"--ptxas-options=-v"]
        status=nv.nvrtcCompileProgram(prog,len(args),(C.c_char_p*len(args))(*args))
        n=C.c_size_t()
        ok(nv.nvrtcGetProgramLogSize(prog,ref(n)))
        log=C.create_string_buffer(n.value)
        ok(nv.nvrtcGetProgramLog(prog,log))
        text=log.value.decode(errors="replace")
        if status:
            raise RuntimeError(text)
        ok(nv.nvrtcGetCUBINSize(prog,ref(n)))
        if not n.value:
            raise RuntimeError("Missing machine code")
        return text
    finally:
        ok(nv.nvrtcDestroyProgram(ref(prog)))


def compile_all(folder,planning,fold=False):
    from device import I,ref,ok,load
    nv,_=load()
    a,b,count=I(),I(),I()
    ok(nv.nvrtcVersion(ref(a),ref(b)))
    ok(nv.nvrtcGetNumSupportedArchs(ref(count)))
    arr=(I*count.value)()
    ok(nv.nvrtcGetSupportedArchs(arr))
    folder.mkdir(exist_ok=True,parents=True)
    info=dict(nvrtc=f"{a.value}.{b.value}",targets=list(arr),planning=planning)
    if fold:
        info["fold"]=True
    (folder/"info.json").write_text(json.dumps(info,indent=2)+"\n",encoding="utf8",newline="\n")
    code=source(planning,fold)
    for sm in arr:
        lines=[]
        for h in ((7,8,9,10) if fold else (7,8,9) if planning else (8,)):
            lines.append(f"DEPTH={h}\n"+compile_one(nv,code,sm,h))
        (folder/f"sm{sm}.txt").write_text("\n".join(lines),encoding="utf8",newline="\n")
        print(f"compiled sm_{sm}",flush=True)


def parse(txt):
    for section in txt.split("Compiling entry function '")[1:]:
        sym=section.split("'")[0]
        registers=int(re.search(r"Used (\d+) registers",section)[1])
        props=re.search(r"(\d+) bytes stack frame, (\d+) bytes spill stores, (\d+) bytes spill loads",section)
        if props is None:
            raise ValueError("No stack or spill report for "+sym)
        yield sym,registers,*map(int,props.groups())


def summary(folder,planning,out,fold=False):
    rows=[]
    info=json.loads((folder/"info.json").read_text(encoding="utf8"))
    assert info["planning"]==planning and len(info["targets"])>0
    assert info.get("fold",False)==fold
    for sm in info["targets"]:
        pieces=(folder/f"sm{sm}.txt").read_text(encoding="utf8").split("DEPTH=")[1:]
        assert len(pieces)==(4 if fold else 3 if planning else 1)
        for part in pieces:
            h,log=part.split("\n",1)
            found=set()
            assert f"sm_{sm}" in log
            for sym,regs,stack,st,ld in parse(log):
                if fold:
                    if sym not in ("triangular","blocked"):
                        continue
                    depth=int(h)
                elif planning:
                    if sym not in {a[0] for a in MENU if a[2]>1}:
                        continue
                    depth=int(h)
                else:
                    if not sym.startswith(("full","packed")):
                        continue
                    depth=int(sym[-1])
                found.add(sym)
                rows.append(dict(sm=sm,h=depth,symbol=sym,registers=regs,
                             stack=stack,spill_stores=st,spill_loads=ld))
            assert len(found)==(2 if fold else 7 if planning else 6)
    save_csv(out/"resources.csv",rows)
    print(len(rows),"compiler records,",sum(v["spill_stores"]+v["spill_loads"]>0 for v in rows),"with spills")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("branch",choices=["packing","planning"])
    p.add_argument("--folder",type=Path)
    p.add_argument("--verify",action="store_true")
    p.add_argument("--fold",action="store_true")
    a=p.parse_args()
    if not __debug__:
        raise RuntimeError("Assertions required")
    planning=a.branch=="planning"
    if a.fold and planning:
        p.error("Folded layouts are in the packing branch")
    name="fold_targets" if a.fold else "targets"
    if a.verify:
        src=a.folder or ROOT/a.branch/name
        with TemporaryDirectory() as tmp:
            summary(src,planning,Path(tmp),a.fold)
            assert (src/"resources.csv").read_bytes()==(Path(tmp)/"resources.csv").read_bytes()
    else:
        dst=a.folder or ROOT/"rerun"/a.branch/name
        compile_all(dst,planning,a.fold)
        summary(dst,planning,dst,a.fold)
