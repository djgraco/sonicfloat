"""Optional libsoxr C-ABI reference for the SonicFloat 5b.4 audit.

No runtime dependency of SonicFloat itself. ABI from public soxr.h
(https://sources.debian.org/src/libsoxr/0.1.2-2/src/soxr.h).
Uses native float I/O, linear-phase VHQ (28-bit design), high-precision
clock and double calculations. A second preset sets passband_end=.95
while preserving stopband_begin=1.0.
"""
import ctypes as C
import ctypes.util
import numpy as np
import math

class IO(C.Structure):
    _fields_=[("itype",C.c_int),("otype",C.c_int),("scale",C.c_double),
              ("e",C.c_void_p),("flags",C.c_ulong)]
class Quality(C.Structure):
    _fields_=[("precision",C.c_double),("phase_response",C.c_double),
              ("passband_end",C.c_double),("stopband_begin",C.c_double),
              ("e",C.c_void_p),("flags",C.c_ulong)]
class Runtime(C.Structure):
    _fields_=[("log2_min_dft_size",C.c_uint),("log2_large_dft_size",C.c_uint),
              ("coef_size_kbytes",C.c_uint),("num_threads",C.c_uint),
              ("e",C.c_void_p),("flags",C.c_ulong)]

class Soxr:
    def __init__(self,bits,wide=False,path=None):
        self.bits=bits
        self.name="soxr_vhq95" if wide else "soxr_vhq"
        self.lib=L=C.CDLL(path or ctypes.util.find_library("soxr") or "libsoxr.so.0")
        def fn(name,types,ret):
            f=getattr(L,name); f.argtypes=types; f.restype=ret;return f
        self.version=fn("soxr_version",[],C.c_char_p)().decode()
        self.io=fn("soxr_io_spec",[C.c_int,C.c_int],IO)(int(bits==64),int(bits==64))
        self.quality=fn("soxr_quality_spec",[C.c_ulong,C.c_ulong],Quality)(6,8|16)
        if wide:
            self.quality.passband_end=.95
            self.quality.stopband_begin=1.
        self.runtime=fn("soxr_runtime_spec",[C.c_uint],Runtime)(1)
        self.oneshot=fn("soxr_oneshot",[C.c_double,C.c_double,C.c_uint,C.c_void_p,C.c_size_t,
            C.POINTER(C.c_size_t),C.c_void_p,C.c_size_t,C.POINTER(C.c_size_t),
            C.POINTER(IO),C.POINTER(Quality),C.POINTER(Runtime)],C.c_char_p)
        self.dtype=np.float32 if bits==32 else np.float64

    def render(self,x,sr,step):
        x=np.ascontiguousarray(x,dtype=self.dtype)
        if x.ndim==1:x=x[:,None]
        n,ch=x.shape
        y=np.empty((math.ceil(n/step)+64,ch),dtype=self.dtype)
        used=C.c_size_t(); made=C.c_size_t()
        err=self.oneshot(sr,sr/step,ch,x.ctypes.data,n,C.byref(used),
             y.ctypes.data,len(y),C.byref(made),C.byref(self.io),
             C.byref(self.quality),C.byref(self.runtime))
        if err:raise RuntimeError(err.decode())
        if used.value!=n:raise RuntimeError(f"libsoxr consumed {used.value} / {n}")
        return y[:made.value].astype(np.float64)
