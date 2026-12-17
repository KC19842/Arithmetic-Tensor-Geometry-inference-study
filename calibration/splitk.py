"""Windows NVRTC implementation for the study's packed INT8 calibration tile."""
import ctypes as C
from pathlib import Path
import torch

P=C.c_void_p
I=C.c_int
ptr=C.byref

def check(code):
    if code:raise RuntimeError('CUDA driver/NVRTC status '+str(code))

class SplitK:
    """One CUDA device, one current stream. Non-reentrant scratch storage."""
    def __init__(self,maxk):
        self.device=torch.cuda.current_device()
        major,minor=torch.cuda.get_device_capability()
        if major<8:raise RuntimeError('This kernel requires SM 80 or higher')
        path=Path(torch.__file__).resolve().parent/'lib'
        nv=C.WinDLL(str(next(path.glob('nvrtc64_*.dll'))))
        self.cu=cu=C.WinDLL('nvcuda.dll')
        code=Path(__file__).with_name('tile.cu').read_bytes()
        prog=P()
        check(nv.nvrtcCreateProgram(ptr(prog),code,b'tile.cu',0,None,None))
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
        self.first=P()
        self.last=P()
        check(cu.cuModuleGetFunction(ptr(self.first),self.module,b'tile_partials'))
        check(cu.cuModuleGetFunction(ptr(self.last),self.module,b'tile_reduce'))
        self.tmp=torch.empty((maxk//512,256),device='cuda',dtype=torch.int32)
        self.maxk=maxk
    def close(self):
        if self.module:
            torch.cuda.synchronize()
            check(self.cu.cuModuleUnload(self.module))
            self.module=P()
    def launch(self,fn,blocks,threads,stream,*vals):
        params=(P*len(vals))(*(C.addressof(v) for v in vals))
        check(self.cu.cuLaunchKernel(fn,blocks,1,1,threads,1,1,0,stream,params,None))
    def __call__(self,x,y,out,k):
        if not self.module or type(k)!=int or k<=0 or k%512 or k>self.maxk:
            raise ValueError('Expect a positive, supported multiple of 512')
        for a,num,dtype in ((x,32*k,torch.int8),(y,8*k,torch.int8),(out,256,torch.int32)):
            if (not a.is_contiguous() or a.device!=self.tmp.device or a.data_ptr()%4
                or a.dtype!=dtype or a.numel()<num or torch.cuda.current_device()!=self.device):
                raise ValueError('Incompatible CUDA tensor')
        # Inputs lie in [-8,8] for the campaign and K<=3*2**21.
        stream=P(torch.cuda.current_stream().cuda_stream)
        tmp=P(self.tmp.data_ptr())
        self.launch(self.first,(k//512+3)//4,128,stream,P(x.data_ptr()),P(y.data_ptr()),tmp,I(k))
        self.launch(self.last,32,256,stream,tmp,P(out.data_ptr()),I(k))
        return out
