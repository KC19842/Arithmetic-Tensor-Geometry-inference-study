"""Read-only board observations. Missing counters remain null. No power or clock changes."""
import ctypes as C
import os
import re
import platform
import subprocess
from time import time_ns


def system_power():
    if os.name!="nt":
        return {}
    status=(C.c_ubyte*12)()
    if C.windll.kernel32.GetSystemPowerStatus(C.byref(status)):
        return {"ac":int(status[0]),"battery_percent":int(status[2])}
    return {}


def config():
    d=dict(system=platform.system(),python=platform.python_version(),**system_power())
    if os.name=="nt":
        try:
            data=subprocess.run(["powercfg","/getactivescheme"],capture_output=True,timeout=5,check=True).stdout
            d["power_scheme"]=re.search(rb"[0-9a-fA-F-]{36}",data)[0].decode()
        except (OSError,subprocess.SubprocessError,TypeError):
            d["power_scheme"]=None
    try:
        keys="name,driver_version,pstate,power.draw,power.limit,clocks.sm,clocks.mem,temperature.gpu,utilization.gpu"
        line=subprocess.run(["nvidia-smi","-i","0","--query-gpu="+keys,"--format=csv,noheader"],
                            capture_output=True,text=True,timeout=8,check=True).stdout.strip()
        d["smi"]=dict(zip(keys.split(","),map(str.strip,line.split(","))))
    except (OSError,subprocess.SubprocessError):
        d["smi"]={}
    return d


class Monitor:
    def __init__(self):
        self.lib=None
        self.handle=C.c_void_p()
        try:
            nv=C.WinDLL("nvml.dll") if os.name=="nt" else C.CDLL("libnvidia-ml.so.1")
            if nv.nvmlInit_v2()==0:
                if nv.nvmlDeviceGetHandleByIndex_v2(0,C.byref(self.handle))==0:
                    self.lib=nv
                else:
                    nv.nvmlShutdown()
        except (OSError,AttributeError):
            pass

    def query(self,name,*args):
        if self.lib is None:
            return None
        x=C.c_uint()
        try:
            if getattr(self.lib,"nvmlDeviceGet"+name)(self.handle,*args,C.byref(x))==0:
                return x.value
        except (OSError,AttributeError):
            pass
        return None

    def observe(self):
        return dict(time_ns=time_ns(),**system_power(),sm_mhz=self.query("ClockInfo",1),
                    memory_mhz=self.query("ClockInfo",2),temperature_c=self.query("Temperature",0),
                    power_mw=self.query("PowerUsage"),pstate=self.query("PerformanceState"))

    def close(self):
        if self.lib is not None:
            self.lib.nvmlShutdown()
            self.lib=None
