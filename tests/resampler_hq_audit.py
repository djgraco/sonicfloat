#!/usr/bin/env python3
"""Stage 5b.3 HQ audit (Apache-2.0); NumPy/SciPy. Three real DSP modes,
fixed-parameter pure resampling and independent dense filter-model scans.
Prior libraries are optional and used only for Legacy/Hann bit-exact checks.
"""
import argparse
import math
from pathlib import Path
import numpy as np
from scipy.fft import rfft, next_fast_len
from resampler_hann_audit import Mode, ratio, render
from resampler_response_audit import db, fit, write_csv
from generate_kaiser_window import table, GRID

RADIUS=192
MODES=("legacy","hann","hq")

def interior(y,r):
    trim=math.ceil((RADIUS*max(1,r)+16)/r)
    assert len(y)>2*trim+16,(len(y),r,trim)
    return y[trim:-trim]

def response_scan():
    # Evaluate actual tabulated/window-interpolated kernel (not a streaming
    # measurement and not a continuous worst-case mathematical guarantee).
    tab=np.array(list(table()))
    for r in (1.001,1.02,1.5,2.,4.,8.,20.,400.):
        n=next_fast_len(math.ceil(16384*r))
        f=np.arange(n//2+1)*2*r/n
        for frac in (0.,.125,.25,.5,.75,.875):
            x=np.arange(math.ceil(frac-RADIUS*r),math.floor(frac+RADIUS*r)+1)-frac
            g=np.minimum(abs(x)*GRID/(RADIUS*r),GRID)
            k=np.minimum(g.astype(int),GRID-1)
            t=g-k
            a=tab[np.abs(k-1)]; b=tab[k]; c=tab[k+1]; d=tab[k+2]
            win=b+t*((-2*a-3*b+6*c-d)/6+t*((a-2*b+c)*.5+t*(-a+3*b-3*c+d)/6))
            h=np.sinc(.975*x/r)*win
            h/=np.sum(h)
            # Roundoff in rFFT only affects the tiny tail, not passband.
            mag=20*np.log10(np.maximum(abs(rfft(h,n)),1e-300))
            pb=mag[f<=.95]; sb=mag[f>=1]
            yield dict(ratio=r,phase=frac,grid_step=2*r/n,
                       pass_min_db=float(pb.min()),pass_max_db=float(pb.max()),
                       stop_max_db=float(sb.max()),
                       stop_worst_frequency_fraction=float(f[np.flatnonzero(f>=1)[np.argmax(sb)]]))

def tone_frequencies(rr):
    values={.1,.5,.8,.9,.94,.95,.96,.97,.975,.98,.99,1.,1.001,1.01,1.02,1.05,1.1,1.25,1.45}
    frequencies={.5*min(1,1/rr)*v for v in values if min(1,1/rr)*v<1}
    if rr in (.5,2.): frequencies.update({1000/44100,8000/44100,16000/44100,20000/44100})
    return sorted(frequencies)

def image(s,tag):
    # At exact 0.5 rate, the main tone is f/2, first image is Nyquist-f/2.
    for hz in (1000.,8000.,16000.,20000.):
        r=.5; f=hz/44100
        x=.5*np.sin(2*np.pi*f*np.arange(8192)+.37)
        y=interior(render(s,x,1.,r)[:,0],r)
        t=np.arange(len(y))*2*np.pi
        main=f*r; spur=.5-main
        A=np.column_stack((np.ones(len(y)),np.cos(t*main),np.sin(t*main),
                           np.cos(t*spur),np.sin(t*spur)))
        coef=np.linalg.lstsq(A,y,rcond=None)[0]
        amp=np.hypot(*coef[1:3]); img=np.hypot(*coef[3:5])
        yield dict(**tag,rate=r,input_hz=hz,main_hz=hz*r,image_hz=spur*44100,
                   main_gain_db=db(amp/.5),image_dbc=db(img/max(amp,1e-300)),
                   image_relative_input_db=db(img/.5))

def startup(s,tag,p,r):
    rr=ratio(p,r)
    expected=1 if rr==1 else (13 if s.mode==0 else math.ceil((32 if s.mode==1 else RADIUS)*max(1,rr))+1)
    # Fixed-duration availability also withholds the first frame until
    # the rounded target is at least one (observable for r=400 Legacy).
    expected=max(expected,math.ceil(rr/2))
    stream=s.create(44100,1)
    try:
        for setter,val in zip(s.setters,(p,p,r,0)): setter(stream,val)
        if expected>1:
            x=np.full(expected-1,.25,dtype=s.dtype)
            assert s.write(stream,x.ctypes.data_as(s.pointer),len(x))
            assert s.available(stream)==0,(tag,rr,expected)
        x=np.array([.25],dtype=s.dtype)
        assert s.write(stream,x.ctypes.data_as(s.pointer),1)
        assert s.available(stream)>0,(tag,rr,expected)
        return dict(**tag,ratio=rr,first_output_after_input_frames=expected,
                    startup_ms_at_44100=expected/44.1)
    finally:s.destroy(stream)

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--lib32",required=True);parser.add_argument("--lib64",required=True)
    parser.add_argument("--old32");parser.add_argument("--old64");parser.add_argument("--out",required=True)
    args=parser.parse_args(); path=Path(args.out);path.mkdir(parents=True,exist_ok=True)
    tones=[]; dc=[]; impulses=[]; streaming=[]; starts=[]; images=[]
    rng=np.random.default_rng(20261230)
    for bits,lib,old in [(32,args.lib32,args.old32),(64,args.lib64,args.old64)]:
        for mode in range(3):
            s=Mode(lib,mode);tag=dict(bits=bits,mode=MODES[mode])
            prior=Mode(old,mode) if old and mode<2 else None
            for p,r in [(1,.5),(1,.75),(1,.917004),(1,1),(1,1.001),(1,1.02),
                        (1,1.5),(1,2),(1,4),(1,8),(1,20)]:
                rr=ratio(p,r)
                n=max(2048,math.ceil(2048*rr))
                for f in tone_frequencies(rr):
                    x=.5*np.sin(2*np.pi*f*np.arange(n)+.37)
                    y=interior(render(s,x,p,r)[:,0],rr)
                    step=math.floor(rr*(1<<48)+.5)/(1<<48)
                    signed=f*step-round(f*step)
                    amplitude,residual,_,state=fit(y,signed)
                    tones.append(dict(**tag,pitch=p,rate=r,ratio=rr,input_hz=f*44100,
                                      input_band_fraction=2*f*max(rr,1),main_gain_db=db(amplitude/.5),
                                      residual_relative_db=db(residual/(.5/np.sqrt(2))),
                                      residual_relative_main_db=db(residual/(max(amplitude,1e-300)/np.sqrt(2))),
                                      fit_status=state))
                y=interior(render(s,np.full(n,.25),p,r)[:,0],rr)
                dc.append(dict(**tag,ratio=rr,max_dc_error_ppm=float(np.max(np.abs(y/.25-1))*1e6)))
                starts.append(startup(s,tag,p,r))
            images.extend(image(s,tag))
            for p,r in [(1,2),(1,4),(1,8),(1,20),(20,20)]:
                rr=ratio(p,r); length=max(1024,int(rr)*160)
                base=(length//2//int(rr))*int(rr)
                phases=range(int(rr)) if rr<=20 else (0,1,7,49,99,199,200,299,399)
                for phase in phases:
                    x=np.zeros(length);x[base+phase]=.8
                    y=render(s,x,p,r)[:,0]; power=np.dot(y,y)
                    impulses.append(dict(**tag,ratio=rr,input_phase=phase,peak=float(np.max(abs(y))),
                                         energy=float(power),center_error_input_frames=(base+phase-np.dot(np.arange(len(y)),y*y)/power*rr) if power else None))
            for p,r in [(1,.05),(1,.5),(1,.917004),(1,1),(1,1.02),(1,1.5),(1,2),(1,8),(1,20),
                        (20,20),(.05,.05),(.5,2),(2,2)]:
                rr=ratio(p,r)
                for n in (1,37,4099) if rr>=.01 else (1,11,37):
                    x=rng.uniform(-.6,.6,(n,2))
                    a=render(s,x,p,r,0,block=37); b=render(s,x,p,r,1,block=997)
                    assert np.array_equal(a,b),(bits,mode,p,r,n)
                    row=dict(**tag,ratio=rr,frames_in=n,frames_out=len(a),streaming_quality_bit_exact=1,previous_bit_exact="")
                    if prior:
                        z=render(prior,x,p,r,0,block=37)
                        assert np.array_equal(a,z),(bits,mode,p,r,n)
                        row["previous_bit_exact"]=1
                    streaming.append(row)
            starts.append(startup(s,tag,20,20))
            print(bits,MODES[mode],"complete",flush=True)
    model=list(response_scan())
    for name,rows in [("tones",tones),("dc",dc),("impulses",impulses),("streaming",streaming),
                      ("startup",starts),("images",images),("kernel_grid",model)]:
        write_csv(path/(name+".csv"),rows)
    print("Rows:",*[len(x) for x in (tones,dc,impulses,streaming,starts,images,model)])

if __name__=="__main__":
    main()
