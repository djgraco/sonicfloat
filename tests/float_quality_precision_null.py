#!/usr/bin/env python3
"""Compare the native float32 and float64 streams before any WAV conversion.
Apache-2.0. Requires float_quality_audit.py in the same directory.
"""
import argparse
import csv
import numpy as np
from scipy.io import wavfile
from float_quality_audit import Sonic, SR, rms, db

p=argparse.ArgumentParser()
p.add_argument("--lib32",required=True)
p.add_argument("--lib64",required=True)
p.add_argument("--stage",required=True)
p.add_argument("--speech",required=True)
p.add_argument("--csv",required=True)
a=p.parse_args()
sr,x=wavfile.read(a.speech)
if sr!=SR: raise ValueError("Speech must be 44100 Hz")
x=x.astype(np.float64); x*=.75/np.max(np.abs(x))
s32=Sonic(a.lib32); s64=Sonic(a.lib64)
if (s32.bits,s64.bits)!=(32,64): raise ValueError("Incorrect build precisions")
rows=[]
for q in (0,1):
    for sp,pitch,r in [(0.5,1,1),(.98,1,1),(1.02,1,1),(2,1,1),(1,1.0905077,1),(1,1,.98),(1,1,2),(.8,1.2,1.1)]:
        u=s32.render(x,sp,pitch,r,q); v=s64.render(x,sp,pitch,r,q)
        n=min(len(u),len(v))
        if not n: raise ValueError("Empty output")
        delta=u[:n]-v[:n]
        rows.append(dict(stage=a.stage,quality=q,speed=sp,pitch=pitch,rate=r,frames32=len(u),frames64=len(v),
                         difference_rms_dbfs=db(rms(delta)),difference_peak_dbfs=db(np.max(np.abs(delta)))))
with open(a.csv,"w",newline="") as f:
    w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
