#!/usr/bin/env python3
"""Measure variable-tempo duration, query accuracy and flush boundary behavior.
Usage: python tests/duration_dynamic_audit.py BUILD_DIR RESULTS_DIR
Build both native precisions with identical flags, name libraries
before_32.so, before_64.so, after_32.so, after_64.so.
Signals are synthetic only.
"""
import ctypes as C
import csv
import math
import pathlib
import random
import sys

build=pathlib.Path(sys.argv[1]).resolve()
results=pathlib.Path(sys.argv[2]).resolve()
results.mkdir(exist_ok=True,parents=True)

class Engine:
    def __init__(self,path,bits):
        lib=C.CDLL(str(path)); ptr=C.c_void_p
        self.sample=C.c_float if bits==32 else C.c_double
        sample=self.sample
        suffix='Float' if bits==32 else 'Double'
        for attr,symbol,args,ret in [
            ('create','CreateStream',[C.c_int,C.c_int],ptr),
            ('destroy','DestroyStream',[ptr],None),
            ('mode','SetResamplerMode',[ptr,C.c_int],C.c_int),
            ('speed','SetSpeed',[ptr,C.c_float],None),
            ('rate','SetRate',[ptr,C.c_float],None),
            ('write','Write'+suffix+'ToStream',[ptr,C.POINTER(sample),C.c_int],C.c_int),
            ('read','Read'+suffix+'FromStream',[ptr,C.POINTER(sample),C.c_int],C.c_int),
            ('available','SamplesAvailable',[ptr],C.c_int),
            ('flush','FlushStream',[ptr],C.c_int),
            ('forecast','GetRemainingOutputFrames',[ptr],C.c_int),
            ('pending','GetPendingInputFrames',[ptr],C.c_int)]:
            try: f=getattr(lib,'sonic'+symbol)
            except AttributeError:
                assert attr in ('forecast','pending')
                continue
            f.argtypes=args;f.restype=ret;setattr(self,attr,f)
    def run(self,mode,profile,rate=1,dc=False,read_often=True):
        s=self.create(48000,1); assert s and self.mode(s,mode)
        self.rate(s,rate)
        total=0; ideal=0.; pos=0
        try:
            for i,(speed,n) in enumerate(profile):
                self.speed(s,speed)
                if dc: values=[.25]*n
                else: values=[.6*math.sin((j+pos)*.031)+.1*math.sin((j+pos)*.067) for j in range(n)]
                a=(self.sample*n)(*values);pos+=n
                assert self.write(s,a,n)
                ideal+=n/(C.c_float(speed).value*C.c_float(rate).value)
                if read_often or i%3==0:
                    k=self.available(s);o=(self.sample*k)()
                    total+=self.read(s,o,k)
            # Changing speed after last real write must not relabel old input.
            self.speed(s,3)
            forecast=self.forecast(s) if hasattr(self,'forecast') else None
            pending=self.pending(s) if hasattr(self,'pending') else None
            ok=self.flush(s)
            k=self.available(s);o=(self.sample*k)()
            assert self.read(s,o,k)==k
            trailing=0
            for v in reversed(o):
                if abs(v)>=1e-8: break
                trailing+=1
            return dict(ideal=math.floor(ideal+.5),emitted=total+k,flush_ok=ok,
                        forecast=forecast,pending_input=pending,flush_output=k,
                        trailing_silence=trailing)
        finally: self.destroy(s)

rng=random.Random(674)
profiles=[[(1.4,100),(.7,500),(1.2,100)],[(.65,301),(1.8,777),(1.2,99)],
          [(.45,2200),(2.3,800),(1,500)],[(2.3,1500),(.45,1500),(1,2000)]]
for _ in range(50):
    profiles.append([(rng.choice([.45,.65,.8,1,1.15,1.75,2.5,4]),
                      rng.randint(30,1800)) for _ in range(rng.randint(4,15))])
rng=random.Random(882)
dc_profiles=[[(rng.choice([.2,.45,.65,.8,1,1.15,1.75,2.5,4,10]),
               rng.randint(30,1800)) for _ in range(rng.randint(4,20))]
             for _ in range(120)]
rows=[];dcrows=[]
for bits in (32,64):
    before=Engine(build/f'before_{bits}.so',bits)
    after=Engine(build/f'after_{bits}.so',bits)
    for i,p in enumerate(profiles):
        for mode in range(3):
            for rate in (1,1.25,2):
                a=before.run(mode,p,rate,read_often=False)
                b=after.run(mode,p,rate,read_often=False)
                ae=a['emitted']-a['ideal'];be=b['emitted']-b['ideal']
                assert a['flush_ok'] and b['flush_ok']
                assert b['forecast']==b['flush_output']
                assert be<=0
                if b['pending_input']>0: assert be==0
                rows.append(dict(bits=bits,profile=i,mode=mode,rate=rate,
                                 ideal=b['ideal'],before_error=ae,after_error=be,
                                 pending_input=b['pending_input'],
                                 forecast=b['forecast'],flush_output=b['flush_output']))
    # More demanding DC stress reveals conventional zero-lookahead leakage
    # at some pending time-stretch tails despite correct length.
    for i,p in enumerate(dc_profiles):
        a=before.run(0,p,dc=True);b=after.run(0,p,dc=True)
        assert a['flush_ok'] and b['flush_ok'] and b['forecast']==b['flush_output']
        dcrows.append(dict(bits=bits,profile=i,ideal=b['ideal'],
                           before_error=a['emitted']-a['ideal'],
                           after_error=b['emitted']-b['ideal'],
                           pending_input=b['pending_input'],
                           before_trailing_silence=a['trailing_silence'],
                           after_trailing_silence=b['trailing_silence']))
for name,data in [('duration_cases.csv',rows),('boundary_dc.csv',dcrows)]:
    with (results/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=data[0].keys());w.writeheader();w.writerows(data)
for name,data in [('tempo',rows),('DC stress',dcrows)]:
    for bits in (32,64):
        group=[x for x in data if x['bits']==bits]
        print(f'{name} float{bits}: {len(group)} cases, '
              f'exact={sum(x["after_error"]==0 for x in group)}, '
              f'previous max error={max(abs(x["before_error"]) for x in group)} frames, '
              f'new max error={max(abs(x["after_error"]) for x in group)} frames.')
        if name=='DC stress':
            print(f'  trailing near-zero frames: previous max={max(x["before_trailing_silence"] for x in group)}, '
                  f'new max={max(x["after_trailing_silence"] for x in group)}, '
                  f'new affected={sum(x["after_trailing_silence"]>0 for x in group)}. '
                  'Not a guarantee of artifact-free flush.')
