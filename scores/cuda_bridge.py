"""Windows NVRTC bridge for the three-field integer score kernels."""
import ctypes as C
from pathlib import Path

import torch

P = C.c_void_p
ptr = C.byref


def check(code):
    if code:
        raise RuntimeError(f'CUDA driver or NVRTC status {code}')


class Kernels:
    """One compiled module on the current CUDA device, launching on its current stream."""

    def __init__(self):
        self.device = torch.cuda.current_device()
        dev = torch.device('cuda', self.device)
        # Ensure a current primary context before calling the driver directly.
        torch.empty(1, device=dev)
        major, minor = torch.cuda.get_device_capability(dev)
        path = Path(torch.__file__).resolve().parent / 'lib'
        nv = C.WinDLL(str(next(path.glob('nvrtc64_*.dll'))))
        self.cu = cu = C.WinDLL('nvcuda.dll')
        code = Path(__file__).with_name('score.cu').read_bytes()
        prog = P()
        check(nv.nvrtcCreateProgram(ptr(prog), code, b'score.cu', 0, None, None))
        try:
            args = (C.c_char_p * 1)(f'--gpu-architecture=sm_{major}{minor}'.encode())
            err = nv.nvrtcCompileProgram(prog, len(args), args)
            length = C.c_size_t()
            if err:
                check(nv.nvrtcGetProgramLogSize(prog, ptr(length)))
                log = C.create_string_buffer(length.value)
                check(nv.nvrtcGetProgramLog(prog, log))
                raise RuntimeError(log.value.decode(errors='replace'))
            check(nv.nvrtcGetCUBINSize(prog, ptr(length)))
            image = C.create_string_buffer(length.value)
            check(nv.nvrtcGetCUBIN(prog, image))
        finally:
            check(nv.nvrtcDestroyProgram(ptr(prog)))
        self.module = P()
        check(cu.cuModuleLoadData(ptr(self.module), image))
        self.func = {}
        try:
            for h in (7, 8, 9):
                for mode in ('full', 'parity', 'packed'):
                    name = mode + str(h)
                    fn = P()
                    check(cu.cuModuleGetFunction(ptr(fn), self.module, name.encode()))
                    self.func[h, mode] = fn
        except Exception:
            self.close()
            raise

    def close(self):
        """Release after all captured graphs that call these kernels have finished."""
        if self.module:
            with torch.cuda.device(self.device):
                torch.cuda.synchronize()
                check(self.cu.cuModuleUnload(self.module))
                self.module = P()
                self.func.clear()

    def score(self, x, tables, y, h, q, simplify=True, packed=False):
        """Write y asynchronously. The caller prevalidates unsigned 3*h-bit codes
        and table values 1..15, and keeps buffers alive until execution completes.
        """
        if not self.module:
            raise RuntimeError('Kernel module already closed')
        if (type(h) is not int or h not in (7, 8, 9)
                or type(q) is not int or not 1 <= q <= 26 or type(simplify) is not bool):
            raise ValueError('Expected h in {7,8,9}, q in [1,26] and a Boolean simplify')
        dev = torch.device('cuda', self.device)
        if torch.cuda.current_device() != self.device:
            raise ValueError('Current CUDA device differs from compiled module')
        for a, dtype in ((x, torch.int32), (tables, torch.uint8), (y, torch.int32)):
            if (not isinstance(a, torch.Tensor) or a.device != dev or a.dtype != dtype
                    or a.layout != torch.strided or not a.is_contiguous() or a.is_neg()):
                raise ValueError('Expected contiguous CUDA int32 queries/output and uint8 tables')
        if type(packed) is not bool or (packed and q != 26):
            raise ValueError("Packing is available at q=26 only")
        if (x.ndim != 2 or x.shape[1] != 4 or y.shape != (x.shape[0],)
                or tables.shape != (3, 1 << h, 1 << (h-int(packed)))):
            raise ValueError('Expected queries [N,4], tables [3,2**h,2**h], output [N]')
        count = x.shape[0]
        if count == 0:
            return y
        if count > 2**31 - 1:
            raise ValueError('Too many queries in one launch')
        lo = y.data_ptr()
        hi = lo + y.numel() * y.element_size()
        if x.data_ptr() % 4 or lo % 4:
            raise ValueError('Expected aligned int32 buffers')
        for a in (x, tables):
            p = a.data_ptr()
            if p < hi and lo < p + a.numel() * a.element_size():
                raise ValueError('Output buffer must be disjoint from input buffers')
        fn = self.func[h, 'packed' if packed else 'parity' if simplify and q == 1 else 'full']
        args = (P(x.data_ptr()), P(tables.data_ptr()), P(lo),
                C.c_uint(count), C.c_uint((1 << q) - 1))
        params = (P * len(args))(*(C.addressof(v) for v in args))
        stream = P(torch.cuda.current_stream().cuda_stream)
        check(self.cu.cuLaunchKernel(fn, (count + 127) // 128, 1, 1,
                                     128, 1, 1, 0, stream, params, None))
        return y
