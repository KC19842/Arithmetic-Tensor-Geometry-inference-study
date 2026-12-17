"""Probe the current user's profiling capability without changing driver settings.

Run separately from any benchmark. Requests the CUPTI counter availability image
for the current CUDA context. Does not claim to measure DRAM counters.
"""
import ctypes as c
import datetime
import json
import os
from pathlib import Path
import shutil

import torch


class Init(c.Structure):
    _fields_ = [("size", c.c_size_t), ("reserved", c.c_void_p)]


class Availability(c.Structure):
    _fields_ = Init._fields_ + [("context", c.c_void_p), ("bytes", c.c_size_t),
                               ("image", c.c_void_p), ("device_level", c.c_uint8)]


def check(record):
    if not torch.cuda.is_available():
        record["status"] = "CUDA unavailable"
        return
    record["device"] = torch.cuda.get_device_name()
    libdir = Path(torch.__file__).parent / "lib"
    path = next(libdir.glob("cupti64_*.dll"), None)
    if not path or os.name != "nt" or c.sizeof(c.c_void_p) != 8:
        record["status"] = "This diagnostic requires the PyTorch Windows x64 CUPTI DLL."
        return
    record["cupti"] = path.name
    with os.add_dll_directory(str(libdir)):
        lib = c.WinDLL(str(path))
    torch.cuda.current_stream().synchronize()

    def call(name, param):
        api = getattr(lib, name)
        api.argtypes, api.restype = [c.c_void_p], c.c_int
        code = api(c.byref(param))
        desc = c.c_char_p()
        lib.cuptiGetResultString(c.c_int(code), c.byref(desc))
        reason = (desc.value or b"Unknown result").decode(errors="replace")
        record["calls"].append(dict(api=name, result=code, description=reason))
        if code:
            record["status"] = f"{name} returned {code} ({reason})"
        return code

    if call("cuptiProfilerInitialize", Init(c.sizeof(Init))):
        return
    try:
        # CUPTI sizes stop at the last field, excluding struct tail padding.
        params = Availability(Availability.device_level.offset + 1)
        if call("cuptiProfilerGetCounterAvailability", params):
            return
        if not 0 < params.bytes < 16*1024*1024:
            record["status"] = "Unexpected availability image size"
            return
        img = c.create_string_buffer(params.bytes)
        params.image = c.addressof(img)
        if not call("cuptiProfilerGetCounterAvailability", params):
            record["availability_image_bytes"] = int(params.bytes)
            record["status"] = "Availability query succeeded. DRAM metric support unverified."
    finally:
        call("cuptiProfilerDeInitialize", Init(c.sizeof(Init)))


if __name__ == "__main__":
    record = dict(time=datetime.datetime.now().astimezone().isoformat(timespec="seconds"),
                  torch=str(torch.__version__), cuda=torch.version.cuda, ncu=shutil.which("ncu"),
                  nsys=shutil.which("nsys"), hardware_dram_bytes=None, calls=[])
    try:
        check(record)
    except (OSError, AttributeError, RuntimeError) as exc:
        record["status"] = str(exc)
    dst = Path(__file__).resolve().parent / "results" / "traffic_probe.json"
    dst.parent.mkdir(exist_ok=True)
    dst.write_text(json.dumps(record, indent=2), encoding="utf-8")
    print(dst.read_text(encoding="utf-8"))
