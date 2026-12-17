import ctypes as C
from pathlib import Path
import torch

P=C.c_void_p
I=C.c_int
ptr=C.byref

def check(code):
    if code:raise RuntimeError('CUDA driver/NVRTC status '+str(code))

class Kernels:
    """Windows NVRTC bridge for the lookup kernels."""
    def __init__(self):
        self.device=torch.cuda.current_device()
        major,minor=torch.cuda.get_device_capability()
        if major<8:raise RuntimeError('This kernel requires SM 80 or higher')
        path=Path(torch.__file__).resolve().parent/'lib'
        nv=C.WinDLL(str(next(path.glob('nvrtc64_*.dll'))))
        self.cu=cu=C.WinDLL('nvcuda.dll')
        code=Path(__file__).with_name('lookup.cu').read_bytes()
        prog=P()
        check(nv.nvrtcCreateProgram(ptr(prog),code,b'lookup.cu',0,None,None))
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

        METHODS=('direct','blocked_sparse','majority_formula','bits','dots')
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


    def launch_query(self,name,x,y,n,q,mats):
        count=len(x)
        dev=torch.device("cuda",self.device)
        if (torch.cuda.current_device()!=self.device or x.device!=dev or y.device!=dev
            or x.shape!=(count,4) or y.shape!=(count,) or count<1
            or x.dtype!=torch.int32 or y.dtype!=torch.int32 or n not in (5,7)
            or q not in (1,3,7) or not x.is_contiguous() or not y.is_contiguous()):
            raise ValueError('Unsupported query layout')
        # Input indices are validated on the host before measurement.
        vals=[P(x.data_ptr()),P(y.data_ptr()),I(count),I(n),I(q)]
        work=count
        if mats:
            w=mats[0].shape[1]
            packed=name.endswith('_packed')
            if packed and q!=1:raise ValueError('Packed kernels require q=1')
            if len(mats)!=4 or not 1<=w<=1024 or any(
                a.shape!=(4**n,w) or a.dtype!=torch.int32 or a.device!=dev or not a.is_contiguous()
                for a in mats):raise ValueError('Incompatible factor arrays')
            vals.extend([I(w)]+[P(a.data_ptr()) for a in mats])
            work*=32
            name='bits' if packed else 'dots'
        elif name not in ('direct','blocked_sparse','majority_formula'):
            raise ValueError('Missing factors')
        self.launch(self.func[name],(work+127)//128,128,P(torch.cuda.current_stream().cuda_stream),*vals)
