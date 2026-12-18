"""NVRTC and driver observations. No profiling privileges or driver changes required."""
import ctypes as C
import json
import platform
import time
import os
import sys
from pathlib import Path
import torch
from cases import ROOT, BASE, MENU, np

P, I, ref = C.c_void_p, C.c_int, C.byref


def ok(status):
    if status:
        raise RuntimeError(f"CUDA/NVRTC status {status}")


def load():
    libs = Path(torch.__file__).resolve().parent/"lib"
    if os.name=="nt":
        return C.WinDLL(str(next(libs.glob("nvrtc64_*.dll")))), C.WinDLL("nvcuda.dll")
    name = os.getenv("NVRTC_LIBRARY")
    if not name:
        matches = list(libs.glob("libnvrtc.so*"))+list(libs.parents[1].glob("nvidia/*/lib/libnvrtc.so*"))
        name = str(matches[0]) if matches else "libnvrtc.so"
    return C.CDLL(name), C.CDLL("libcuda.so.1")


def hardware():
    import importlib.util
    dev = torch.cuda.get_device_properties(0)
    fields = ("name","major","minor","total_memory","multi_processor_count","warp_size",
              "max_threads_per_block","max_threads_per_multi_processor","regs_per_multiprocessor",
              "shared_memory_per_block","shared_memory_per_multiprocessor","L2_cache_size",
              "memory_clock_rate","memory_bus_width")
    info = {key:getattr(dev,key) for key in fields}
    info.update(python=platform.python_version(),system=platform.system(),numpy=np.__version__,
                cuda=torch.version.cuda,torch=str(torch.__version__))
    path = ROOT/"probe_traffic.py"
    spec = importlib.util.spec_from_file_location("traffic",path)
    traffic = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(traffic)
    rec = dict(calls=[])
    try:
        traffic.check(rec)
    except (OSError,RuntimeError,AttributeError) as e:
        rec["status"]=type(e).__name__
    info.update(counter_probe=rec)
    return info


def symbol_for(name,h):
    return ("full"+str(h) if name=="byte" else "packed"+str(h)
            if name in ("packed","g64","g256") else name)


def subset(source,h,enabled):
    """Drop unused entry points before JIT. Multiple block sizes share one symbol."""
    import re
    allowed={symbol_for(name,h) for name in enabled}
    out=[]
    for line in source.splitlines(keepends=True):
        found=re.match(rb"^(?:SCORE_KERNEL|ENTRY)\((\w+)",line)
        if found and found[1].decode() not in allowed:
            continue
        out.append(line)
    return b"".join(out)


class Module:
    def __init__(self, h, info, plan=True, probe=False, enabled=None, fold=False):
        self.h = h
        started = time.perf_counter()
        nv,cu = load()
        self.cu=cu
        source = (ROOT/"scores/score.cu").read_bytes()
        if plan:
            source += b"\n" + (ROOT/"planning/variants.cu").read_bytes()
        if fold:
            if plan or enabled is not None or h not in (7,8,9,10):
                raise ValueError("Separate layout panel required")
            source += b"\n"+(ROOT/"packing/symmetric.cu").read_bytes()
        if probe:
            source += b"\n" + (ROOT/"phase2/latency.cu").read_bytes()
        if enabled is not None:
            if not enabled or not set(enabled)<={r[0] for r in (MENU if plan else BASE)}:
                raise ValueError("Unknown or empty kernel set")
            source=subset(source,h,enabled)
        program=P()
        ok(nv.nvrtcCreateProgram(ref(program),source,b"phase2.cu",0,None,None))
        options = [("--gpu-architecture=sm_%d%d"%(info["major"],info["minor"])).encode(),
                   f"-DDEPTH={h}".encode(),b"--ptxas-options=-v"]
        try:
            rc = nv.nvrtcCompileProgram(program,len(options),(C.c_char_p*len(options))(*options))
            length = C.c_size_t()
            ok(nv.nvrtcGetProgramLogSize(program,ref(length)))
            log=C.create_string_buffer(length.value)
            ok(nv.nvrtcGetProgramLog(program,log))
            self.log = log.value.decode(errors="replace")
            if rc:
                raise RuntimeError(self.log)
            ok(nv.nvrtcGetCUBINSize(program,ref(length)))
            image=C.create_string_buffer(length.value)
            ok(nv.nvrtcGetCUBIN(program,image))
        finally:
            ok(nv.nvrtcDestroyProgram(ref(program)))
        self.module=P()
        ok(cu.cuModuleLoadData(ref(self.module),image))
        self.compile_ms=round((time.perf_counter()-started)*1000,3)
        self.meta={}
        self.fn={}
        entries=MENU if plan else BASE
        if fold:
            entries=entries+[("triangular",128,1,0),("blocked",128,1,0)]
        for name,block,per,rows in entries:
            if enabled is not None and name not in enabled:
                continue
            symbol=symbol_for(name,h)
            func=P()
            ok(cu.cuModuleGetFunction(ref(func),self.module,symbol.encode()))
            self.fn[name]=func
            meta=dict(h=h,plan=name,symbol=symbol,block=block,per=per,rows=rows)
            for attr,key in ((1,"static_smem"),(3,"local_bytes"),(4,"registers")):
                v=I()
                ok(cu.cuFuncGetAttribute(ref(v),attr,func))
                meta[key]=v.value
            smem=3*rows*(1<<h)//2
            if smem+meta["static_smem"] > info["shared_memory_per_block"]:
                raise RuntimeError("Insufficient shared memory for full menu")
            active=I()
            ok(cu.cuOccupancyMaxActiveBlocksPerMultiprocessor(ref(active),func,block,C.c_size_t(smem)))
            if active.value == 0:
                raise RuntimeError("Infeasible launch")
            meta.update(dynamic_smem=smem,active_blocks=active.value,
                        occupancy=active.value*block/info["max_threads_per_multi_processor"])
            self.meta[name]=meta

    def launch(self, name, x, f, y):
        # Internal only. prepare() has checked value ranges and complete tiles.
        m=self.meta[name]
        n=len(x)
        d=1<<self.h
        expected=(3,d,d if name=="byte" else d//2)
        if name in ("triangular","blocked"):
            side=1 if name=="triangular" else 16
            expected=(3,d*(d+side)//4)
        if (n<1024 or n%1024 or n>2**30 or x.shape!=(n,4) or y.shape!=(n,) or
            x.dtype!=torch.int32 or y.dtype!=torch.int32 or f.dtype!=torch.uint8 or
            f.shape!=expected or
            any(a.device!=torch.device("cuda",0) or not a.is_contiguous() or
                a.storage_offset()!=0 for a in (x,f,y)) or len({a.data_ptr() for a in (x,f,y)})!=3):
            raise ValueError("Invalid buffers")
        vals=(P(x.data_ptr()),P(f.data_ptr()),P(y.data_ptr()),I(n),I((1<<26)-1))
        params=(P*5)(*(C.addressof(v) for v in vals))
        ok(self.cu.cuLaunchKernel(self.fn[name],n//(m["block"]*m["per"]),1,1,
             m["block"],1,1,m["dynamic_smem"],P(torch.cuda.current_stream().cuda_stream),params,None))

    def close(self):
        torch.cuda.synchronize()
        ok(self.cu.cuModuleUnload(self.module))
