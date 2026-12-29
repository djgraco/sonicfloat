#!/usr/bin/env python3
"""SonicFloat 5b.1: rate-only frequency, impulse, DC and clock diagnostics.

Apache-2.0. Requires NumPy and float_quality_audit.py (SciPy dependency).
This measurement harness does not change or approve the current DSP.
"""
import argparse
import csv
import math
from pathlib import Path
import numpy as np
import float_quality_audit as qa
from scipy.optimize import minimize_scalar

BLOCK = 4093
CURRENT = [(1., r) for r in (.05,.1,.25,.5,.75,.917004,.98,1.,
    1.001,1.02,1.0905077,1.25,1.333333,1.5,2.,2.01,3.,4.,8.,20.)] + [
    (.05,.05),(.5,2.),(2.,.5),(2.,2.),(20.,20.)]
REFERENCE = [(1.,r) for r in (.5,.75,.917004,1.,1.02,1.5,2.,3.,4.,8.,20.)]
CROSS = [(1.,r) for r in (.5,.917004,1.,1.02,1.5,2.,8.,20.)]
RATES = (8000,16000,22050,48000,96000,192000)
MAIN_SR = 44100
FLOOR = -300.
INPUT_PEAK = .5
PHASE = .37

def db(v):
    return float(20*np.log10(max(abs(float(v)),1e-15)))

def clock(kind,sr,pitch,rate):
    # Both speed and pitch are set to pitch, so the stretch ratio is 1.
    # Upstream/4a truncate a derived sample rate before integer phase scheduling.
    p=float(np.float32(pitch)); r=float(np.float32(rate))
    requested=p*r
    if kind=="current":
        step=math.floor(requested*(1<<48)+.5)/(1<<48)
    else:
        rr=float(np.float32(np.float32(p)*np.float32(r)))
        if rr==1: return requested,1.
        old=sr; new=int(np.float32(sr)/np.float32(rr))
        while new>16384 or old>16384:
            new >>= 1; old >>= 1
        if new<=0: raise ValueError("Reference clock underflows")
        step=old/new
    return requested,step

def controls(sonic,sr,pitch,rate,quality,x,block=BLOCK):
    qa.SR=sr
    y=sonic.render(x,pitch,pitch,rate,quality,block=block)[:,0]
    if not np.isfinite(y).all(): raise RuntimeError("Non-finite samples")
    return y

def expected(n,requested):
    return int(math.floor(n/requested+.5))

def cut(y,step):
    # No startup/flush transients: leave a 24-input-frame margin on both ends.
    trim=max(1,int(math.ceil(24/step)))
    if len(y)<=2*trim+16: raise RuntimeError(f"Too short: {len(y)} trim {trim}")
    return y[trim:-trim]

def fit(y,nu):
    # nu is signed normalized frequency in cycles per OUTPUT sample.
    # Fit DC, cosine and sine simultaneously so noncoherent blocks are valid.
    # Exact folding to DC or Nyquist is phase-dependent; keep these cases
    # explicitly labeled instead of treating them as normal gain estimates.
    a=abs(nu)
    if a<1e-12:
        return abs(float(np.mean(y))),qa.rms(y-np.mean(y)),float(np.mean(y)),"dc"
    if abs(a-.5)<1e-12:
        v=np.where(np.arange(len(y))%2, -1., 1.)
        A=np.column_stack((np.ones(len(y)),v))
        coef=np.linalg.lstsq(A,y,rcond=None)[0]
        return abs(float(coef[1])),qa.rms(y-A@coef),float(coef[0]),"nyquist"
    t=np.arange(len(y),dtype=np.float64)*(2*np.pi*nu)
    A=np.column_stack((np.ones(len(y)),np.cos(t),np.sin(t)))
    c=np.linalg.lstsq(A,y,rcond=None)[0]
    state="ok" if min(a,.5-a)*len(y)>=2 else "near_degenerate"
    return float(np.hypot(c[1],c[2])),qa.rms(y-A@c),float(c[0]),state

def freq_grid(sr,requested,dense):
    # Grid in fractions of the source Nyquist frequency, augmented near
    # the ideal downsampling band edge 1/r and at named audio frequencies.
    values=list(np.linspace(.025,.975,39) if dense else (.05,.25,.49,.8,.95))
    if dense:
        values += [.01,.98,.99]
        if requested>1:
            edge=1/requested
            values += [edge*f for f in (.5,.75,.9,.95,.98,1.,1.02,1.05,1.1,1.25,1.5,2.)]
        values += [2*f/sr for f in (100,1000,4000,8000,10000,16000,20000)]
    # Floating duplicate keys are rounded only for deduplication.
    return sorted(set(round(f,12) for f in values if 0<f<1))

def tone_row(sonic,name,kind,sr,pitch,rate,q,nynorm):
    requested,step=clock(kind,sr,pitch,rate)
    # Aim for at least 4096 output frames, and at least 2048 input frames.
    # The extreme 0.0025 case uses 512 input frames and avoids a huge clip.
    n=max(512 if requested<.01 else 2048,int(math.ceil(4096*requested)))
    f=.5*nynorm
    x=INPUT_PEAK*np.sin(2*np.pi*f*np.arange(n)+PHASE)
    y=controls(sonic,sr,pitch,rate,q,x)
    yi=cut(y,step)
    raw=f*step
    signed=raw-round(raw)
    amp,res,dc,state=fit(yi,signed)
    nominal_raw=f*requested
    nominal_fold=nominal_raw-round(nominal_raw)
    # Non-main residual vs input scale (not relative to a near-zero fitted tone).
    gain=db(amp/INPUT_PEAK)
    return dict(implementation=name,sample_rate=sr,quality=q,pitch=pitch,rate=rate,
                requested_ratio=requested,clock_ratio=step,
                clock_error_ppm=1e6*(step/requested-1),input_nyquist_fraction=nynorm,
                input_hz=f*sr,output_fold_hz=abs(signed)*sr,
                nominal_output_fold_hz=abs(nominal_fold)*sr,
                band="pass" if nominal_raw<.5-1e-10 else ("stop" if nominal_raw>.5+1e-10 else "edge"),
                fit_status=state,frames_in=n,frames_out=len(y),
                duration_error_frames=len(y)-expected(n,requested),
                analyzed_frames=len(yi),main_gain_db=gain,
                output_rms_relative_db=db(qa.rms(yi)/(INPUT_PEAK/math.sqrt(2))),
                spur_rms_relative_db=db(res/(INPUT_PEAK/math.sqrt(2))),
                dc_relative_db=db(dc/INPUT_PEAK),
                output_peak=float(np.max(np.abs(y))))

def impulse_rows(sonic,name,kind,sr,pitch,rate,q):
    requested,step=clock(kind,sr,pitch,rate)
    # At exact integral ratios cover every input phase (at least twice,
    # except 400 where one full cycle suffices). For nonintegral rates, use
    # 32 consecutive input positions: diagnostic, not exhaustive phase coverage.
    integer=abs(requested-round(requested))<1e-12 and requested>=1
    count=(max(32,2*int(round(requested))) if requested<400 else 400) if integer else 32
    if requested<.01: count=8
    elif requested<.25: count=16
    n=max(512 if requested<.01 else 4096, 8*int(math.ceil(requested))+count)
    base=n//3
    for i in range(count):
        x=np.zeros(n); pos=base+i; x[pos]=.8
        y=controls(sonic,sr,pitch,rate,q,x)
        if not len(y): raise RuntimeError("Empty impulse output")
        mag=np.abs(y); ids=np.flatnonzero(mag>1e-12)
        power=float(np.sum(y*y))
        centroid=float(np.dot(np.arange(len(y)),y*y)/power) if power else None
        yield dict(implementation=name,sample_rate=sr,quality=q,pitch=pitch,rate=rate,
                   requested_ratio=requested,clock_ratio=step,input_index=pos,
                   frames_in=n,frames_out=len(y),
                   duration_error_frames=len(y)-expected(n,requested),
                   peak=float(np.max(mag)),support_samples=len(ids),
                   span_samples=int(ids[-1]-ids[0]+1) if len(ids) else 0,
                   first_index=int(ids[0]) if len(ids) else None,
                   peak_index=int(np.argmax(mag)) if len(ids) else None,
                   centroid_index=centroid,
                   equivalent_input_center_offset=pos-centroid*step if centroid is not None else None,
                   energy_ratio=power*step/(.8*.8),exactly_zero=int(not np.any(y)))

def dc_row(sonic,name,kind,sr,pitch,rate,q):
    requested,step=clock(kind,sr,pitch,rate)
    n=max(512 if requested<.01 else 2048,int(math.ceil(4096*requested)))
    y=controls(sonic,sr,pitch,rate,q,np.full(n,.25))
    yi=cut(y,step)/.25
    return dict(implementation=name,sample_rate=sr,pitch=pitch,rate=rate,quality=q,
                requested_ratio=requested,clock_ratio=step,frames_in=n,frames_out=len(y),
                duration_error_frames=len(y)-expected(n,requested),
                gain_min_db=db(np.min(yi)),gain_max_db=db(np.max(yi)),
                gain_mean_db=db(np.mean(yi)),gain_ppm_max=float(np.max(np.abs(yi-1))*1e6))

def startup_row(sonic,name,kind,sr,pitch,rate,q):
    requested,step=clock(kind,sr,pitch,rate)
    stream=sonic.create(sr,1)
    if not stream: raise RuntimeError("create failed")
    x=np.array([.25],dtype=sonic.dtype)
    try:
        for setter,value in zip(sonic.setters,(pitch,pitch,rate,q)): setter(stream,value)
        first=None; count=0
        for n in range(1,max(64,int(math.ceil(requested))+16)+1):
            if not sonic.write(stream,x.ctypes.data_as(sonic.pointer),1): raise RuntimeError("write failed")
            count=sonic.available(stream)
            if count:
                first=n;break
        return dict(implementation=name,sample_rate=sr,pitch=pitch,rate=rate,quality=q,
                    requested_ratio=requested,clock_ratio=step,first_available_after_input_frames=first,
                    available_output_frames=count,probe_limit_input_frames=max(64,int(math.ceil(requested))+16))
    finally:
        sonic.destroy(stream)

def write_csv(path,rows):
    rows=list(rows)
    if not rows: raise ValueError("Empty result")
    columns=list(dict.fromkeys(k for row in rows for k in row))
    with open(path,"w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=columns);w.writeheader();w.writerows(rows)

def kernel_surface(out):
    # Independent mathematical reconstruction of the Hann-sinc lookup.
    # It is NOT a measurement of a running stream. 257 fractional phases
    # and 1001 normalized frequencies establish phase-envelope bounds.
    grid=np.arange(601)/50
    table=(.5*(1-np.cos(2*np.pi*grid/12)))*np.sinc(grid-6)
    table[np.arange(0,601,50)]=0;table[300]=1
    phases=np.linspace(0,1,257)
    taps=np.arange(12)
    coeff=np.interp((taps[None,:]+1-phases[:,None])*50,np.arange(601),table)
    fractions=np.linspace(0,1,1001)
    H=coeff@np.exp(1j*np.pi*taps[:,None]*fractions[None,:])
    # Relative to ideal interpolation centered at 5+phase input samples.
    Hrel=H*np.exp(-1j*np.pi*(5+phases[:,None])*fractions[None,:])
    rows=[]
    for i,nynorm in enumerate(fractions):
        mag=np.abs(H[:,i])
        rows.append(dict(input_nyquist_fraction=nynorm,phase_min_gain_db=db(mag.min()),
                    phase_max_gain_db=db(mag.max()),phase_half_gain_db=db(mag[128]),
                    phase_rms_gain_db=db(np.sqrt(np.mean(mag*mag))),
                    max_complex_error_db=db(np.max(np.abs(Hrel[:,i]-1)))))
    write_csv(out/"kernel_phase_envelope.csv",rows)
    write_csv(out/"kernel_phase_dc.csv",
              [dict(fractional_phase=p,dc_gain=float(v)) for p,v in zip(phases,coeff.sum(axis=1))])

def image_rows(sonic,name,kind):
    # Strongest non-main spectral component on a longer interior segment.
    # This is intended to identify imaging, not simply integrated residual.
    sr=MAIN_SR
    for rate in (.5,.75,.917004,.98,1.001,1.02,1.0905077,1.5,2.,2.01):
        req,step=clock(kind,sr,1.,rate)
        for f_hz in (1000.,8000.,16000.,20000.):
            f=f_hz/sr
            n=max(16384,int(math.ceil(24576*req)))
            x=INPUT_PEAK*np.sin(2*np.pi*f*np.arange(n)+PHASE)
            y=cut(controls(sonic,sr,1.,rate,0,x),step)
            signed=f*step-round(f*step)
            tt=np.arange(len(y))*(2*np.pi)
            A=np.column_stack((np.ones(len(y)),np.cos(tt*signed),np.sin(tt*signed)))
            c=np.linalg.lstsq(A,y,rcond=None)[0]
            residual=y-A@c
            main_amp=float(np.hypot(c[1],c[2]))
            w=np.hanning(len(y)); Y=np.abs(np.fft.rfft(w*residual))
            k=int(np.argmax(Y[1:])+1)
            lo=max(0.,(k-1)/len(y));hi=min(.5,(k+1)/len(y))
            def cost(nu):
                a=np.dot(w*residual,np.cos(tt*nu));b=np.dot(w*residual,np.sin(tt*nu))
                return -(a*a+b*b)
            nu=minimize_scalar(cost,bounds=(lo,hi),method="bounded",
                               options={"xatol":1e-12}).x if hi>lo else lo
            amp=2*math.sqrt(max(0.,-cost(nu)))/np.sum(w)
            spur=db(amp/INPUT_PEAK)
            yield dict(implementation=name,sample_rate=sr,rate=rate,clock_ratio=step,
                       input_hz=f_hz,main_fold_hz=abs(signed)*sr,
                       main_gain_db=db(main_amp/INPUT_PEAK),
                       residual_rms_relative_db=db(qa.rms(residual)/(INPUT_PEAK/math.sqrt(2))),
                       strongest_spur_hz=nu*sr if spur>=-120 else None,
                       strongest_spur_relative_input_db=spur,
                       strongest_spur_relative_main_dbc=db(amp/max(main_amp,1e-300)))

def equivalence_rows(sonic,name):
    # Native read results; use exactly representable compound products, so
    # their effective phase steps are mathematically identical.
    rng=np.random.default_rng(20261229)
    x=rng.uniform(-.6,.6,(4099,2))
    base_sr=MAIN_SR
    def output(sr,p,r,q,block=BLOCK):
        qa.SR=sr
        return sonic.render(x,p,p,r,q,block=block)
    def compare(kind,label,a,b):
        n=min(len(a),len(b))
        return dict(implementation=name,comparison=kind,setting=label,
                    frames_a=len(a),frames_b=len(b),exact_equal=int(np.array_equal(a,b)),
                    max_abs_diff=float(np.max(np.abs(a[:n]-b[:n]))) if n else None)
    for r in (.05,.5,.917004,1.,1.001,1.02,1.5,2.,8.,20.):
        a=output(base_sr,1.,r,0)
        yield compare("quality",str(r),a,output(base_sr,1.,r,1))
        yield compare("write_blocks",str(r),a,output(base_sr,1.,r,0,257))
        for sr in RATES:
            yield compare("sample_rate_normalized",f"{r} / {sr}",a,output(sr,1.,r,0))
    for p,r in ((.5,2.),(2.,.5),(2.,2.),(4.,.5),(.25,2.)):
        yield compare("compound_controls",f"{p} * {r}",output(base_sr,p,r,0),
                      output(base_sr,1.,p*r,0))

def impulse_examples(sonic,name,kind):
    # Return all nonzero samples of four isolated impulse responses per
    # setting, including exact-zero cases. Do not truncate low-amplitude taps.
    sr=MAIN_SR; n=4096
    ratios=(.05,.5,.917004,1.,1.02,1.5,2.,2.01,4.,20.) if kind=="current" else (.5,.917004,1.,1.5,2.,4.,20.)
    for rate in ratios:
        req,step=clock(kind,sr,1.,rate)
        for pos in range(2048,2052):
            x=np.zeros(n);x[pos]=.8
            y=controls(sonic,sr,1.,rate,0,x)
            indices=np.flatnonzero(y)
            if not len(indices):
                yield dict(implementation=name,sample_rate=sr,rate=rate,clock_ratio=step,
                           input_index=pos,frames_out=len(y),output_index=None,
                           sample=0.,exactly_zero=1)
            else:
                for i in indices:
                    yield dict(implementation=name,sample_rate=sr,rate=rate,clock_ratio=step,
                               input_index=pos,frames_out=len(y),output_index=int(i),
                               sample=float(y[i]),exactly_zero=0)

def extra_probes(sonic,name,kind,out):
    write_csv(out/f"{name}_images.csv",image_rows(sonic,name,kind))
    write_csv(out/f"{name}_impulse_samples.csv",impulse_examples(sonic,name,kind))
    if kind=="current":
        write_csv(out/f"{name}_equivalence.csv",equivalence_rows(sonic,name))

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--lib")
    p.add_argument("--name")
    p.add_argument("--kind",choices=("current","stage4a","upstream"))
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--kernel-only",action="store_true")
    p.add_argument("--probes-only",action="store_true")
    a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=True)
    if a.kernel_only:
        kernel_surface(a.out);return
    if not (a.lib and a.name and a.kind): p.error("--lib, --name and --kind are required")
    s=qa.Sonic(a.lib,a.kind=="upstream")
    current=a.kind=="current"
    if a.probes_only:
        extra_probes(s,a.name,a.kind,a.out);return
    pairs=CURRENT if current else REFERENCE
    tones=[]; impulses=[]; dc=[]; startup=[]
    for pitch,rate in pairs:
        req,_=clock(a.kind,MAIN_SR,pitch,rate)
        # Compound extremes get sparse but edge-aware tests. For equal unity
        # products include explicit bypass checks (2*.5, .5*2).
        dense=req>=.01 and req<=20 and pitch==1.
        freqs=freq_grid(MAIN_SR,req,dense)
        if not dense and req>1:
            freqs=sorted(set(freqs+[.5/req,.9/req,1.1/req]))
        for f in freqs:
            tones.append(tone_row(s,a.name,a.kind,MAIN_SR,pitch,rate,0,f))
        # Quality 1 duplicate probe, sufficient to verify independent paths;
        # use the same normalized-grid frequency as a Q0 measurement.
        for f in freqs[::max(1,len(freqs)//5)]:
            tones.append(tone_row(s,a.name,a.kind,MAIN_SR,pitch,rate,1,f))
        dc.append(dc_row(s,a.name,a.kind,MAIN_SR,pitch,rate,0))
        startup.append(startup_row(s,a.name,a.kind,MAIN_SR,pitch,rate,0))
        impulses.extend(impulse_rows(s,a.name,a.kind,MAIN_SR,pitch,rate,0))
        print(a.name,"main",pitch,rate,"tones",len(tones),"impulses",len(impulses),flush=True)
    if current:
        for sr in RATES:
            for pitch,rate in CROSS:
                req,_=clock(a.kind,sr,pitch,rate)
                for f in freq_grid(sr,req,False):
                    tones.append(tone_row(s,a.name,a.kind,sr,pitch,rate,0,f))
                dc.append(dc_row(s,a.name,a.kind,sr,pitch,rate,0))
                startup.append(startup_row(s,a.name,a.kind,sr,pitch,rate,0))
            print(a.name,"cross",sr,len(tones),flush=True)
    for label,rows in [("tones",tones),("impulses",impulses),("dc",dc),("startup",startup)]:
        write_csv(a.out/f"{a.name}_{label}.csv",rows)
    extra_probes(s,a.name,a.kind,a.out)
    print(a.name,"done",len(tones),len(impulses),len(dc),len(startup),flush=True)
if __name__=="__main__":
    main()
