#!/usr/bin/env python3
"""Stage 5b.2 comparison; Apache-2.0. Requires NumPy and SciPy.
Run with --lib32 and --lib64 built from sonic.c; optional --old32/64
compare Legacy to a pre-5b.2 build of the same precision.
"""
import argparse
import ctypes as C
import math
from pathlib import Path
import numpy as np
import float_quality_audit as qa
from resampler_response_audit import db, fit, write_csv

class Mode(qa.Sonic):
    def __init__(self, path, mode):
        super().__init__(path)
        create = self.create
        self.mode = mode
        setmode = self.lib.sonicSetResamplerMode
        setmode.argtypes = [C.c_void_p, C.c_int]
        setmode.restype = C.c_int
        def create_stream(sr, channels):
            s = create(sr, channels)
            if not s:
                raise RuntimeError("create failed")
            if not setmode(s, mode):
                self.destroy(s)
                raise RuntimeError("mode selection failed")
            return s
        self.create = create_stream

def ratio(p,r):
    return float(np.float32(p))*float(np.float32(r))

def render(s,x,p,r,quality=0,block=1021,sr=44100):
    qa.SR=sr
    y=s.render(x,p,p,r,quality,block)
    assert len(y)==math.floor(len(x)/ratio(p,r)+.5)
    assert np.isfinite(y).all()
    return y

def interior(y,r):
    # Exclude both modes' boundary transients, including scaled Hann support.
    trim=math.ceil((32*max(1,r)+16)/r)
    assert len(y)>2*trim+16
    return y[trim:-trim]

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--lib32",required=True)
    parser.add_argument("--lib64",required=True)
    parser.add_argument("--old32")
    parser.add_argument("--old64")
    parser.add_argument("--out",required=True)
    args=parser.parse_args()
    path=Path(args.out); path.mkdir(parents=True,exist_ok=True)
    tones=[]; dc=[]; impulses=[]; streaming=[]; startup=[]
    rng=np.random.default_rng(20261229)
    for bits,lib,old in [(32,args.lib32,args.old32),(64,args.lib64,args.old64)]:
        for mode in [0,1]:
            s=Mode(lib,mode)
            tag=dict(bits=bits,mode=["legacy","hann"][mode])
            for p,r in [(1,.05),(1,.5),(1,.917004),(1,1),(1,1.02),(1,1.5),
                        (1,2),(1,4),(1,8),(1,20),(20,20),(.05,.05)]:
                rr=ratio(p,r)
                n=max(512 if rr<.01 else 2048,math.ceil((256 if rr==400 else 2048)*rr))
                # Test band fractions relative to min(source,target) Nyquist.
                fs={.1,.5,.8,.9,.95,.98,1.,1.02,1.1,1.25,1.45}
                frequencies={.5*min(1,1/rr)*v for v in fs if min(1,1/rr)*v<1}
                if rr in (.5,2.): frequencies.update({1000/44100,8000/44100,16000/44100,20000/44100})
                for f in sorted(frequencies):
                    x=.5*np.sin(2*np.pi*f*np.arange(n)+.37)
                    y=interior(render(s,x,p,r)[:,0],rr)
                    signed=f*rr-round(f*rr)
                    amplitude,residual,_,state=fit(y,signed)
                    tones.append(dict(**tag,pitch=p,rate=r,ratio=rr,input_hz=f*44100,
                                      input_band_fraction=2*f*max(rr,1),main_gain_db=db(amplitude/.5),
                                      residual_relative_db=db(residual/(.5/np.sqrt(2))),
                                      residual_relative_main_db=db(residual/(max(amplitude,1e-300)/np.sqrt(2))),
                                      fit_status=state))
                y=interior(render(s,np.full(n,.25),p,r)[:,0],rr)
                dc.append(dict(**tag,pitch=p,rate=r,ratio=rr,max_dc_error_ppm=float(np.max(np.abs(y/.25-1))*1e6)))
                # Impulses positioned in the interior, at every phase for rates <=20.
                if rr>=1 and rr==int(rr):
                    phases=list(range(int(rr))) if rr<=20 else [0,1,2,7,19,49,99,199,200,299,399]
                    length=max(512,int(rr)*160)
                    base=(length//2//int(rr))*int(rr)
                    for phase in phases:
                        x=np.zeros(length); x[base+phase]=.8
                        y=render(s,x,p,r)[:,0]
                        energy=np.dot(y,y); centroid=np.dot(np.arange(len(y)),y*y)/energy if energy else None
                        impulses.append(dict(**tag,ratio=rr,input_phase=phase,peak=float(np.max(np.abs(y))),
                                             energy=float(energy),center_error_input_frames=(base+phase-centroid*rr) if energy else None))
                # One-frame streaming startup (excluding the extreme large-radius case).
                if rr<=20:
                    stream=s.create(44100,1)
                    try:
                        for setter,val in zip(s.setters,(p,p,r,0)): setter(stream,val)
                        x=np.array([.25],dtype=s.dtype)
                        for i in range(1,math.ceil(32*max(1,rr))+3):
                            assert s.write(stream,x.ctypes.data_as(s.pointer),1)
                            if s.available(stream): break
                        startup.append(dict(**tag,ratio=rr,first_output_after_input_frames=i if s.available(stream) else None))
                    finally: s.destroy(stream)
                x=rng.uniform(-.6,.6,(127 if rr<.01 else 4099,2))
                a=render(s,x,p,r,0,block=37)
                b=render(s,x,p,r,1,block=997)
                assert np.array_equal(a,b),(bits,mode,p,r)
                row=dict(**tag,ratio=rr,frames=len(a),streaming_quality_bit_exact=1,legacy_previous_bit_exact="")
                if old and mode==0:
                    previous=qa.Sonic(old)
                    z=render(previous,x,p,r,0,block=37)
                    assert np.array_equal(a,z),(bits,mode,p,r)
                    row["legacy_previous_bit_exact"]=1
                streaming.append(row)
            print(bits,mode,"complete",flush=True)
    for name,rows in [("tones",tones),("dc",dc),("impulses",impulses),("streaming",streaming),("startup",startup)]:
        write_csv(path/(name+".csv"),rows)
    print("Rows:",*[len(x) for x in (tones,dc,impulses,streaming,startup)])

if __name__=="__main__":
    main()
