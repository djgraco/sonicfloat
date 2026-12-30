#!/usr/bin/env python3
"""Compare 5b4 and 5c.1 shared libraries, built with identical compiler flags."""
import ctypes as C
import csv
import math
import pathlib
import sys

build=pathlib.Path(sys.argv[1]).resolve()
results=pathlib.Path(sys.argv[2]).resolve()
results.mkdir(exist_ok=True,parents=True)

class Library:
    def __init__(self,path,bits):
        self.lib=C.CDLL(str(path))
        self.ty=C.c_float if bits==32 else C.c_double
        self.types={}
        for name,ret,args in [
            ('sonicCreateStream',C.c_void_p,[C.c_int,C.c_int]),
            ('sonicDestroyStream',None,[C.c_void_p]),
            ('sonicSetResamplerMode',C.c_int,[C.c_void_p,C.c_int]),
            ('sonicSetRate',None,[C.c_void_p,C.c_float]),
            ('sonicSetPitch',None,[C.c_void_p,C.c_float]),
            ('sonicSetSpeed',None,[C.c_void_p,C.c_float]),
            ('sonicSetVolume',None,[C.c_void_p,C.c_float]),
            ('sonicWriteNativeToStream',C.c_int,[C.c_void_p,C.POINTER(self.ty),C.c_int]),
            ('sonicReadNativeFromStream',C.c_int,[C.c_void_p,C.POINTER(self.ty),C.c_int]),
            ('sonicFlushStream',C.c_int,[C.c_void_p]),
            ('sonicSamplesAvailable',C.c_int,[C.c_void_p]),
            ('sonicSetResamplerHistoryFrames',C.c_int,[C.c_void_p,C.c_int])]:
            symbol=name
            if 'Native' in name: symbol=name.replace('Native','Float' if bits==32 else 'Double')
            try: f=getattr(self.lib,symbol)
            except AttributeError:
                assert name=='sonicSetResamplerHistoryFrames'
                continue
            f.restype=ret; f.argtypes=args
            setattr(self,name,f)
    def create(self,mode,reserve):
        s=self.sonicCreateStream(48000,2)
        assert s and self.sonicSetResamplerMode(s,mode)
        if reserve: assert self.sonicSetResamplerHistoryFrames(s,reserve)
        return s
    def write(self,s,values):
        a=(self.ty*len(values))(*values)
        assert self.sonicWriteNativeToStream(s,a,len(values)//2)
    def read(self,s):
        n=self.sonicSamplesAvailable(s)
        a=(self.ty*(2*n))()
        assert self.sonicReadNativeFromStream(s,a,n)==n
        return bytes(a)
    def read_values(self,s):
        a=self.read(s)
        return (self.ty*(len(a)//C.sizeof(self.ty))).from_buffer_copy(a)

def render(lib,mode,reserve,speed,pitch,rate,block,n):
    s=lib.create(mode,reserve)
    try:
        lib.sonicSetSpeed(s,speed);lib.sonicSetPitch(s,pitch);lib.sonicSetRate(s,rate)
        lib.sonicSetVolume(s,1.3)
        out=[]
        for start in range(0,n,block):
            data=[x for i in range(start,min(n,start+block))
                  for x in (1.1*math.sin(i*.137)+.2*math.cos(i*1.87),
                            1e-10*math.cos(i*.7))]
            lib.write(s,data);out.append(lib.read(s))
        assert lib.sonicFlushStream(s);out.append(lib.read(s))
        return out
    finally: lib.sonicDestroyStream(s)

def dc_transition(lib,mode,reserve,start_rate):
    s=lib.create(mode,reserve)
    try:
        lib.sonicSetRate(s,start_rate)
        lib.write(s,[.25,-.25]*4096)
        lib.read(s)
        lib.sonicSetRate(s,8)
        lib.write(s,[.25,-.25]*4096)
        y=lib.read_values(s)
        # no input edges in this region; the first result must remain DC.
        return len(y)//2,max(abs(abs(v)-.25) for v in y[:80]),y[0]
    finally: lib.sonicDestroyStream(s)

fixed=[];dc=[]
for bits in (32,64):
    before=Library(build/f'before_{bits}.so',bits)
    after=Library(build/f'after_{bits}.so',bits)
    for mode in range(3):
        for speed,pitch,rate,n in [(1,1,1,2049),(1,1,.5,2049),(1,1,.917004,2049),
                                  (1,1,1.02,2049),(1,1,2,2049),(1,1,8,2049),
                                  (1,1,20,2049),(1,1,.05,129),(2,2,2,2049),
                                  (.75,1,1.25,4096),(1.4,.85,.7,4096),
                                  (2,1.25,1,4096)]:
            for block in (17,513):
                a=render(before,mode,0,speed,pitch,rate,block,n)
                for reserve in (0,4096):
                    b=render(after,mode,reserve,speed,pitch,rate,block,n)
                    fixed.append([bits,mode,reserve,speed,pitch,rate,n,block,
                                  sum(map(len,b))//(bits//8*2),a==b])
                    assert a==b,(bits,mode,reserve,speed,pitch,rate,block)
        if mode:
            for start_rate in (1,.5):
                for name,lib,reserve in [('5b4',before,0),('5c1 default',after,0),
                                         ('5c1 reserved',after,4096)]:
                    cnt,err,first=dc_transition(lib,mode,reserve,start_rate)
                    dc.append([bits,mode,start_rate,name,reserve,cnt,err,first])
                    if reserve: assert err<1e-12
with (results/'fixed_bit_identity.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['bits','mode','reserve','speed','pitch','rate','input_frames','block','output_frames','all_blocks_bit_equal']);w.writerows(fixed)
with (results/'history_transition.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['bits','mode','from_rate','version','reserve','output_frames','max_abs_dc_error_first_40','first_sample']);w.writerows(dc)
print(f'{len(fixed)} fixed-setting tests: every output block bit-identical.')
print(f'{len(dc)} DC transition measurements: reserved history passes.')
