import ctypes as C
from pathlib import Path
import torch

P=C.c_void_p
I=C.c_int
ptr=C.byref

def check(code):
    if code:raise RuntimeError('CUDA driver/NVRTC status '+str(code))

class Heads:
    """Windows NVRTC bridge for the four 21-bit lookup kernels."""
    def __init__(self):
        self.device=torch.cuda.current_device()
        major,minor=torch.cuda.get_device_capability()
        if major<8:raise RuntimeError('This kernel requires SM 80 or higher')
        path=Path(torch.__file__).resolve().parent/'lib'
        nv=C.WinDLL(str(next(path.glob('nvrtc64_*.dll'))))
        self.cu=cu=C.WinDLL('nvcuda.dll')
        code=Path(__file__).with_name('head.cu').read_bytes()
        prog=P()
        check(nv.nvrtcCreateProgram(ptr(prog),code,b'head.cu',0,None,None))
        try:
            args=(C.c_char_p*1)(f'--gpu-architecture=sm_{major}{minor}'.encode())
            err=nv.nvrtcCompileProgram(prog,len(args),args)
            length=C.c_size_t()
            if err:
                check(nv.nvrtcGetProgramLogSize(prog,ptr(length)))
                log=C.create_string_buffer(length.value)
                check(nv.nvrtcGetProgramLog(prog,log))
                raise RuntimeError(log.value.decode())
            check(nv.nvrtcGetCUBINSize(prog,ptr(length)))
            image=C.create_string_buffer(length.value)
            check(nv.nvrtcGetCUBIN(prog,image))
        finally:
            check(nv.nvrtcDestroyProgram(ptr(prog)))
        self.module=P()
        check(cu.cuModuleLoadData(ptr(self.module),image))

        from model import METHODS
        self.func={}
        for name in METHODS:
            self.func[name]=P()
            check(cu.cuModuleGetFunction(ptr(self.func[name]),self.module,name.encode()))
    def close(self):
        if self.module:
            torch.cuda.synchronize()
            check(self.cu.cuModuleUnload(self.module))
            self.module=P()
    def launch(self,fn,blocks,threads,stream,*vals):
        params=(P*len(vals))(*(C.addressof(v) for v in vals))
        check(self.cu.cuLaunchKernel(fn,blocks,1,1,threads,1,1,0,stream,params,None))

    def __call__(self,method,digits,out):
        count=digits.numel()//28
        if (not digits.is_contiguous() or not out.is_contiguous() or count<1
            or digits.numel()!=28*count or out.numel()!=5*count
            or torch.cuda.current_device()!=self.device or digits.device.index!=self.device
            or digits.device!=out.device or not digits.is_cuda
            or digits.dtype!=torch.int64 or out.dtype!=torch.int32):
            raise ValueError('Incompatible digit or output tensor')
        self.launch(self.func[method],(count+63)//64,64,P(torch.cuda.current_stream().cuda_stream),
                    P(digits.data_ptr()),P(out.data_ptr()),I(count))
