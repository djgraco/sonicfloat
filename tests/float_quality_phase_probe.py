#!/usr/bin/env python3
"""Diagnostic for phase-dependent impulse loss and aliasing at rate=2.
Apache-2.0. Requires float_quality_audit.py in the same directory.
"""
import argparse
import csv
import numpy as np
from float_quality_audit import Sonic, SR, interior, rms, db, peak_freq

p=argparse.ArgumentParser()
p.add_argument("--lib",required=True)
p.add_argument("--name",required=True)
p.add_argument("--csv",required=True)
p.add_argument("--upstream",action="store_true")
a=p.parse_args()
s=Sonic(a.lib,a.upstream)
rows=[]
for q in (0,1):
    for offset in range(4):
        x=np.zeros(4096)
        x[2048+offset]=.8
        y=s.render(x,1,1,2,q)[:,0]
        rows.append(dict(implementation=a.name,quality=q,signal="impulse",input_index=2048+offset,
                         frames_out=len(y),peak_linear=float(np.max(np.abs(y))),
                         peak_index=int(np.argmax(np.abs(y))),
                         nonzero=int(np.count_nonzero(np.abs(y)>1e-8))))
    x=.5*np.sin(2*np.pi*16000*np.arange(SR)/SR)
    full=s.render(x,1,1,2,q)[:,0]
    y=interior(full)
    rows.append(dict(implementation=a.name,quality=q,signal="16000_Hz_alias",
                     frames_out=len(full),analysis_frames=len(y),peak_linear=float(np.max(np.abs(y))),
                     alias_expected_hz=12100,alias_measured_hz=peak_freq(y,12100),rms_dbfs=db(rms(y))))
keys=list(dict.fromkeys(k for r in rows for k in r))
with open(a.csv,"w",newline="") as f:
    w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows(rows)
