#!/usr/bin/env python3
"""SonicFloat 5b.4: repeatable, synthetic-signal SRC comparison (Apache-2.0).

Inspired by https://src.hydrogenaudio.org/technical and
https://src.infinitewave.ca/faq.html, not an implementation of either scoring
system. NumPy/SciPy, optional system libsoxr (required for full comparison).
Run with --lib32 --lib64 --out [--soxr PATH].
All measurements use actual float32 control ratio, no PCM conversion/dither.
"""
import argparse
import csv
import math
from pathlib import Path
import numpy as np
from resampler_hann_audit import Mode
import float_quality_audit as qa
from soxr_reference import Soxr

PAIRS=((96000,44100),(44100,48000),(48000,44100),(48000,24000),(24000,48000))
PRIMARY=PAIRS[:2]
FLOOR=1e-15
AMP=.5
MODES=("legacy","hann","hq")
FRACS=(.01,.025,.05,.1,.25,.5,.7,.75,.8,.825,.85,.875,.9,.91,.92,.93,.94,.945,.95,
       .955,.96,.965,.97,.975,.98,.985,.99,.995,.999,1.001,1.005,1.01,1.02,1.03,
       1.05,1.075,1.1,1.15,1.2,1.25,1.4,1.6,1.8,2.0)
TWO_FREQ=(64.6,6998.3)
TWO_AMP=(.5,.125)
TWO_PHASE=(.37,.91)

def db(v): return float(20*np.log10(max(abs(float(v)),FLOOR)))
def rms(x):return float(np.sqrt(np.mean(np.asarray(x)**2))) if len(x) else 0.
def wrap(x):return (x+np.pi)%(2*np.pi)-np.pi
def step(sr,dr):return float(np.float32(sr/dr))
def fold(nu):return abs(nu-round(nu))
def native(x,bits):return np.asarray(x,dtype=np.float32 if bits==32 else np.float64)

class Sonic:
    def __init__(self,path,mode,bits):
        self.core=Mode(path,mode);self.bits=bits;self.name=MODES[mode]
        assert self.core.bits==bits
    def render(self,x,sr,r,block=1021):
        qa.SR=sr
        y=self.core.render(native(x,self.bits),1.,1.,r,0,block=block)
        assert len(y)==math.floor(len(x)/r+.5),(self.name,sr,r,len(x),len(y))
        return y

def convert(s,x,sr,r,block=1021):
    y=s.render(native(x,s.bits),sr,r,block=block) if isinstance(s,Sonic) else s.render(native(x,s.bits),sr,r)
    assert np.isfinite(y).all(),(s.name,s.bits,sr,r)
    assert abs(len(y)-math.floor(len(x)/r+.5))<=1,(s.name,len(x),len(y),r)
    return y

def trim(y,sr,r,sec=.030):
    m=math.ceil(sec*sr/r)
    assert len(y)>2*m+64,(len(y),m)
    idx=np.arange(m,len(y)-m,dtype=np.float64)
    return y[m:len(y)-m],idx

def waveform(t,freq,amp,phase):
    return sum(a*np.sin(2*np.pi*f*t+p) for f,a,p in zip(freq,amp,phase))

def fit(y,t,freq,phase=None):
    """Fit DC and simultaneous sinusoidal components at known frequencies.
    t is actual input-clock time in seconds, not nominal destination clock.
    Returns amplitude, phase relative to known input, full fit residual.
    """
    if phase is None:phase=np.zeros(len(freq))
    u=[2*np.pi*f*t+p for f,p in zip(freq,phase)]
    A=np.column_stack([np.ones(len(t))]+[v for z in u for v in (np.sin(z),np.cos(z))])
    c,_,rank,_=np.linalg.lstsq(A,y,rcond=None)
    amp=np.hypot(c[1::2],c[2::2])
    ph=np.arctan2(c[2::2],c[1::2])
    return amp,ph,y-A@c,rank==A.shape[1]

def calibration(s,sr,r):
    n=math.ceil(.14*sr);f=239.
    x=AMP*np.sin(2*np.pi*f*np.arange(n)/sr+.37)
    y,idx=trim(convert(s,x,sr,r)[:,0],sr,r)
    a,p,_,ok=fit(y,idx*r/sr,[f],[.37])
    assert ok and a[0]>.4
    return float(p[0]/(2*np.pi*f)*sr)

def tone_rows(s,sr,dr,r,delay,tag):
    lower=.5*min(sr,sr/r)
    n=math.ceil(.14*sr)
    t=np.arange(n)/sr
    for frac in FRACS:
        f=frac*lower
        if not 0<f<.99999*sr/2:continue
        # Avoid degenerate folded DC/Nyquist and nearly coincident images.
        nu=fold(f*r/sr)
        if min(nu,.5-nu)<1e-8:continue
        x=AMP*np.sin(2*np.pi*f*t+.37)
        y,idx=trim(convert(s,x,sr,r)[:,0],sr,r)
        tt=idx*r/sr
        a,p,res,ok=fit(y,tt,[f],[.37])
        if not ok:continue
        # First interpolation image, when physically below output Nyquist.
        img=sr-f
        img_dbc=None;img_db=None
        if r<1 and img<sr/(2*r) and abs(img-f)>1:
            aa,_,_,rank_ok=fit(y,tt,[f,img],[.37,0.])
            if rank_ok:
                img_dbc=db(aa[1]/max(aa[0],FLOOR));img_db=db(aa[1]/AMP)
        yield dict(**tag,frequency_hz=f,fraction_lower_nyquist=frac,folded_actual_output_hz=nu*sr/r,
            gain_db=db(a[0]/AMP),phase_deg=float(p[0]*180/np.pi),
            corrected_phase_deg=float(wrap(p[0]-2*np.pi*f*delay/sr)*180/np.pi),
            fit_residual_dbfs=db(rms(res)*math.sqrt(2)),first_image_dbc=img_dbc,
            first_image_db_relative_input=img_db)

def two_tone(s,sr,dr,r,delay,tag):
    n=math.ceil(1.5*sr); t=np.arange(n)/sr
    x=waveform(t,TWO_FREQ,TWO_AMP,TWO_PHASE)
    y,idx=trim(convert(s,x,sr,r)[:,0],sr,r,.10)
    tt=idx*r/sr
    a,p,res,ok=fit(y,tt,TWO_FREQ,TWO_PHASE)
    assert ok
    ideal=waveform(tt+delay/sr,TWO_FREQ,TWO_AMP,TWO_PHASE)
    raw=waveform(tt,TWO_FREQ,TWO_AMP,TWO_PHASE)
    # Inspect harmonic/intermodulation positions, not a pure THD measure:
    # residual includes rounding and interpolation images.
    f1,f2=TWO_FREQ
    candidates=[2*f1,3*f1,2*f2,3*f2,f2-f1,f2+f1,2*f2-f1,2*f2+f1,f2-2*f1,f2+2*f1]
    cand=[]
    for f in candidates:
        z=fold(f*r/sr)*sr/r
        if z>1 and all(abs(z-b)>1 for b in [*TWO_FREQ,*cand]):cand.append(z)
    aa,_,_,ok=fit(y,tt,[*TWO_FREQ,*cand])
    return dict(**tag,delay_input_frames=delay,main1_gain_db=db(a[0]/TWO_AMP[0]),
        main2_gain_db=db(a[1]/TWO_AMP[1]),
        phase1_corrected_deg=float(wrap(p[0]-2*np.pi*f1*delay/sr)*180/np.pi),
        phase2_corrected_deg=float(wrap(p[1]-2*np.pi*f2*delay/sr)*180/np.pi),
        raw_null_dbfs=db(rms(y-raw)*math.sqrt(2)),
        aligned_null_dbfs=db(rms(y-ideal)*math.sqrt(2)),
        residual_after_two_tone_fit_dbfs=db(rms(res)*math.sqrt(2)),
        highest_tested_harmonic_im_dbfs=db(max(aa[2:])) if ok and cand else None)

def sweeps(s,sr,dr,r,delay,tag):
    duration=3.; n=int(duration*sr);t=np.arange(n)/sr
    lo=100.;hi=.98*sr/2;lower=.5*min(sr,sr/r)
    for kind in ("linear","log"):
        if kind=="linear":
            def frequency(t):return lo+(hi-lo)*t/duration
            def phi(t):return 2*np.pi*(lo*t+(hi-lo)*t*t/(2*duration))+.37
        else:
            k=math.log(hi/lo)/duration
            def frequency(t):return lo*np.exp(k*t)
            def phi(t):return 2*np.pi*lo*np.expm1(k*t)/k+.37
        x=AMP*np.sin(phi(t))
        y=convert(s,x,sr,r)[:,0]
        chunk=max(1024,round(dr*.04)); margin=round(dr*.05)
        for start in range(margin,len(y)-margin-chunk+1,chunk):
            j=np.arange(start,start+chunk); tt=(j*r+delay)/sr
            f0,f1=frequency(tt[[0,-1]])
            seg=y[j];ideal=AMP*np.sin(phi(tt))
            region="pass" if f1<=.8*lower else ("stop" if f0>=1.05*lower else "edge")
            yield dict(**tag,sweep=kind,time_s=float(np.mean(tt)),f_min_hz=float(f0),f_max_hz=float(f1),
                 region=region,output_rms_relative_db=db(rms(seg)/(AMP/math.sqrt(2))),
                 aligned_error_db_relative_input=db(rms(seg-ideal)/(AMP/math.sqrt(2))))

def impulse_rows(s,sr,dr,r,tag):
    # Multi-phase pulse train, not HA's exact common-grid reconstruction:
    # float controls cannot express non-dyadic ratios exactly.
    gap=round(.08*sr); nph=2 if r==2 else (1 if r==.5 else 16)
    pos=[]
    for j in range(nph):
        base=(j+1)*gap
        if r in (2.,.5):
            p=base+j
        else:
            choices=base+np.arange(1000)
            phase=choices/r%1
            aim=j/nph
            p=int(choices[np.argmin(abs((phase-aim+.5)%1-.5))])
        pos.append(p)
    x=np.zeros((nph+2)*gap)
    x[pos]=.8
    y=convert(s,x,sr,r)[:,0]
    for p in pos:
        center=p/r;half=math.floor(.032*sr/r)
        j=np.arange(max(0,round(center)-half),min(len(y),round(center)+half+1))
        z=y[j];power=np.sum(z*z);peak=np.max(abs(z))
        if not power:
            yield dict(**tag,input_frame=p,actual_phase=center%1,peak=0.,centroid_offset_input_frames=None,
                       peak_offset_output_frames=None,pre_energy_percent=None,post_energy_percent=None,
                       tail_after_1ms_dbc=None,tail_before_1ms_dbc=None)
            continue
        mu=float(np.dot(j,z*z)/power)
        # Exclude +/- one output frame from the energy split; compare
        # ringing tails beyond 1 ms relative to this impulse's peak.
        pre=j<mu-1;post=j>mu+1
        tail=sr/r*.001
        before=abs(z[j<mu-tail]);after=abs(z[j>mu+tail])
        yield dict(**tag,input_frame=p,actual_phase=center%1,peak=float(peak),
          centroid_offset_input_frames=float((mu-center)*r),
          peak_offset_output_frames=float(j[np.argmax(abs(z))]-center),
          pre_energy_percent=float(100*np.sum(z[pre]**2)/power),
          post_energy_percent=float(100*np.sum(z[post]**2)/power),
          tail_after_1ms_dbc=db(np.max(after)/peak) if len(after) else None,
          tail_before_1ms_dbc=db(np.max(before)/peak) if len(before) else None)

def low_level(s,sr,dr,r,tag):
    n=round(.25*sr);t=np.arange(n)/sr
    x=waveform(t,(239.,6998.3),(.55,.14),(.37,.91))
    a=convert(s,x,sr,r)[:,0]
    a,idx=trim(a,sr,r)
    for level in (-20,-100,-150,-200,-300,-600):
        scale=10**(level/20)
        y=convert(s,x*scale,sr,r)[:,0]
        z=y[idx.astype(int)]/scale
        yield dict(**tag,input_scale_db=level,output_peak_dbfs=db(np.max(abs(y))),
             normalized_scale_error_db=db(rms(z-a)/max(rms(a),FLOOR)),
             normalized_gain_db=db(rms(z)/max(rms(a),FLOOR)),
             finite=bool(np.isfinite(y).all()),nonzero=bool(np.any(y)))

def roundtrip(s,sr,dr,tag,profile):
    # Bandlimited multitone with a separate near-edge tone; no music.
    r=step(sr,dr);rr=step(dr,sr)
    n=round(.7*sr);t=np.arange(n)/sr; lower=.5*min(sr,dr)
    fractions=(.45,.65) if profile=='midband' else (.65,.95)
    freqs=(239.,997.,fractions[0]*lower,fractions[1]*lower)
    amps=(.20,.15,.13,.10);phases=(.37,.91,.16,1.21)
    y=waveform(t,freqs,amps,phases);clock=1.
    for cycle in range(1,6):
        y=convert(s,y,sr,r)[:,0];y=convert(s,y,dr,rr)[:,0];clock*=r*rr
        k=np.arange(round(.10*sr),len(y)-round(.10*sr))
        tt=k*clock/sr;z=y[k]
        aa,pp,res,ok=fit(z,tt,freqs,phases)
        assert ok
        delay=float(pp[0]/(2*np.pi*freqs[0])*sr)
        ideal=waveform(tt+delay/sr,freqs,amps,phases)
        yield dict(**tag,profile=profile,cycles=cycle,frames_in=n,frames_out=len(y),effective_clock_product=clock,
             fitted_delay_original_frames=delay,aligned_null_dbfs=db(rms(z-ideal)*math.sqrt(2)),
             after_fit_residual_dbfs=db(rms(res)*math.sqrt(2)),
             gain_239_db=db(aa[0]/amps[0]),gain_997_db=db(aa[1]/amps[1]),
             fraction_3=fractions[0],fraction_4=fractions[1],gain_3_db=db(aa[2]/amps[2]),gain_4_db=db(aa[3]/amps[3]))

def gapless(s,sr,dr,r,delay,tag):
    # Deliberately reset/flush between the two files, not a claim of
    # supported gapless behavior. Distinguish that from block streaming.
    n=round(.40*sr)+33;split=round(.20*sr)+17;t=np.arange(n)/sr
    x=waveform(t,(239.,1000.),(.562341325,.421696503),(.37,.91))
    a=convert(s,x,sr,r,257)[:,0];b=convert(s,x,sr,r,4093)[:,0]
    L=convert(s,x[:split],sr,r)[:,0];R=convert(s,x[split:],sr,r)[:,0]
    z=np.concatenate((L,R));k=len(L)
    common=min(len(a),len(z));window=round(.005*dr)
    err=z[:common]-a[:common]
    ideal_clock=np.concatenate(((np.arange(len(L))*r+delay)/sr,
                    (split+np.arange(len(R))*r+delay)/sr))
    ideal_restart=waveform(ideal_clock,(239.,1000.),(.562341325,.421696503),(.37,.91))
    restart_err=z-ideal_restart
    cont_ideal=waveform((np.arange(len(a))*r+delay)/sr,(239.,1000.),(.562341325,.421696503),(.37,.91))
    return dict(**tag,continuous_frames=len(a),independent_frames=len(z),
        length_difference=len(z)-len(a),continuous_block_bit_exact=int(np.array_equal(a,b)) if isinstance(s,Sonic) else None,
        join_peak_difference_dbfs=db(np.max(abs(err[max(0,k-window):min(common,k+window)]))),
        remote_post_join_rms_difference_dbfs=db(rms(err[min(k+5*window,common):])*math.sqrt(2)),
        restart_corrected_join_peak_dbfs=db(np.max(abs(restart_err[max(0,k-window):min(len(z),k+window)]))),
        continuous_join_peak_error_dbfs=db(np.max(abs((a-cont_ideal)[max(0,k-window):min(len(a),k+window)]))),
        restart_grid_error_output_frames=len(L)-split/r)

def superposition(s,sr,dr,r,tag):
    n=round(.25*sr);t=np.arange(n)/sr
    base=.65*np.sin(2*np.pi*239*t+.37)
    ref=convert(s,base,sr,r)[:,0];_,idx=trim(ref,sr,r);i=idx.astype(int)
    # Native I/O precision matters when a weak signal is added to a loud
    # one. This is intentionally different from the standalone-level test.
    for lev in (-100,-160,-200):
        small=10**(lev/20)*np.sin(2*np.pi*6998.3*t+.91)
        y=convert(s,np.column_stack((base+small,small)),sr,r)
        expected=convert(s,small,sr,r)[:,0]
        delta=y[i,0]-ref[i]
        e=rms(expected[i])
        yield dict(**tag,weak_signal_dbfs=lev,
             combined_delta_error_db_relative_weak=db(rms(delta-expected[i])/max(e,FLOOR)),
             independent_channel_delta_db_relative_weak=db(rms(y[i,1]-expected[i])/max(e,FLOOR)),
             weak_channel_nonzero=int(np.any(y[:,1])),
             combined_delta_rms_dbfs=db(rms(delta)*math.sqrt(2)))
    # Above full scale remains a linear floating signal (no PCM clipping).
    high=convert(s,base*2.,sr,r)[:,0]
    yield dict(**tag,weak_signal_dbfs="headroom_x2",
             combined_delta_error_db_relative_weak=db(rms(high[i]/2-ref[i])/max(rms(ref[i]),FLOOR)),
             independent_channel_delta_db_relative_weak=None,weak_channel_nonzero=None,
             combined_delta_rms_dbfs=db(np.max(abs(high))))

def integration(s,sr=48000):
    # Sinusoid plus a silent stereo channel: isolates pitch accuracy,
    # silence, finite output, exact duration and headroom. Test the actual
    # Sonic stretch+rate path, unlike SRC-only tests.
    qa.SR=sr; n=sr//2;t=np.arange(n)/sr;f=440.
    x=np.column_stack((1.10*np.sin(2*np.pi*f*t+.37),np.zeros(n)))
    for speed,pitch,rate in ((.8,1.,1.),(1.2,1.,1.),(1.,.917004,1.),
                             (1.,1.0905077,1.),(.8,1.2,1.1),(1.2,.8,.9),
                             (1.,1.,2.),(1.,1.,.5),(1.,1.,1.)):
        a,b,c=map(lambda v:float(np.float32(v)),(speed,pitch,rate))
        y=s.core.render(native(x,s.bits),a,b,c,0,block=257)
        count=math.floor(n/(a*c)+.5)
        assert len(y)==count and np.isfinite(y).all() and np.max(abs(y[:,1]))==0
        z=y[len(y)//5:len(y)*4//5,0]
        target=f*b*c
        measured=qa.peak_freq(z,target)
        yield dict(bits=s.bits,mode=s.name,sample_rate=sr,speed=speed,pitch=pitch,rate=rate,
                frames_in=n,frames_out=len(y),expected_frames=count,peak=float(np.max(abs(y[:,0]))),
                silent_channel_peak=float(np.max(abs(y[:,1]))),expected_pitch_hz=target,measured_pitch_hz=float(measured),
                pitch_error_ppm=float((measured/target-1)*1e6))

def compound_transients(s,sr=48000):
    qa.SR=sr;n=int(.6*sr);t=np.arange(n)/sr
    env=np.zeros(n)
    for begin,end in ((.035,.13),(.19,.31),(.37,.51)):
        q=(t>=begin)&(t<end);env[q]=np.sin(np.pi*(t[q]-begin)/(end-begin))**2
    x=env*(.40*np.sin(2*np.pi*137*t)+.18*np.sin(2*np.pi*411*t)+.09*np.sin(2*np.pi*1233*t))
    x[int(.16*sr)]=.8;x[int(.34*sr)]=-.8
    # The same waveform at a very low level in channel two tests the
    # shared linear weight path through stretch+resampling.
    xx=np.column_stack((x,1e-10*x))
    for speed,pitch,rate in ((.8,1.2,1.1),(1.2,.8,.9),(1.,1.09,1.),(.8,1.,1.),(1.,1.,1.)):
        a,b,c=map(lambda v:float(np.float32(v)),(speed,pitch,rate))
        y=s.core.render(native(xx,s.bits),a,b,c,0,block=257)
        z=s.core.render(native(xx,s.bits),a,b,c,0,block=4093)
        count=math.floor(n/(a*c)+.5)
        assert len(y)==len(z)==count and np.isfinite(y).all() and np.isfinite(z).all()
        yield dict(bits=s.bits,mode=s.name,sample_rate=sr,speed=speed,pitch=pitch,rate=rate,
                frames_in=n,frames_out=len(y),peak=float(np.max(abs(y[:,0]))),
                max_first_difference=float(np.max(abs(np.diff(y[:,0])))),
                channel_scaling_error_db_relative=db(rms(y[:,1]/1e-10-y[:,0])/max(rms(y[:,0]),FLOOR)),
                block_bit_exact=int(np.array_equal(y,z)),block_difference_rms_dbfs=db(rms(y[:,0]-z[:,0])*math.sqrt(2)))

def write(path,rows):
    if not rows:return
    with path.open("w",newline="",encoding="utf-8") as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]))
        writer.writeheader();writer.writerows(rows)

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--lib32",required=True);p.add_argument("--lib64",required=True)
    p.add_argument("--soxr");p.add_argument("--out",required=True)
    a=p.parse_args();out=Path(a.out);out.mkdir(parents=True,exist_ok=True)
    tables={k:[] for k in ("tones","two_tone","sweeps","impulses","low_level","roundtrip","gapless","integration","compound_transients","superposition","clock","reference_config")}
    for sr,dr in PAIRS:
        r=step(sr,dr);nom=sr/dr
        tables["clock"].append(dict(input_sr=sr,nominal_output_sr=dr,nominal_ratio=nom,sonic_actual_ratio=r,
            ratio_error_ppm=(r/nom-1)*1e6,actual_output_sr=sr/r,duration_error_ms_per_hour=3600000*(nom/r-1)))
    for bits,lib in ((32,a.lib32),(64,a.lib64)):
        for s in [Sonic(lib,k,bits) for k in range(3)]+[Soxr(bits,w,a.soxr) for w in (False,True)]:
            if isinstance(s,Soxr):
                q=s.quality
                tables["reference_config"].append(dict(bits=bits,mode=s.name,version=s.version,precision=q.precision,
                   passband_end=q.passband_end,stopband_begin=q.stopband_begin,phase_response=q.phase_response,flags=q.flags))
            for sr,dr in PAIRS:
                r=step(sr,dr);tag=dict(bits=bits,mode=s.name,input_sr=sr,nominal_output_sr=dr,actual_ratio=r)
                delay=calibration(s,sr,r)
                tables["tones"].extend(tone_rows(s,sr,dr,r,delay,tag))
                tables["two_tone"].append(two_tone(s,sr,dr,r,delay,tag))
                tables["impulses"].extend(impulse_rows(s,sr,dr,r,tag))
                tables["gapless"].append(gapless(s,sr,dr,r,delay,tag))
                if (sr,dr) in PRIMARY:
                    tables["sweeps"].extend(sweeps(s,sr,dr,r,delay,tag))
                    tables["low_level"].extend(low_level(s,sr,dr,r,tag))
                    for profile in ("midband","near_edge"):
                        tables["roundtrip"].extend(roundtrip(s,sr,dr,tag,profile))
                    tables["superposition"].extend(superposition(s,sr,dr,r,tag))
            if isinstance(s,Sonic):
                tables["integration"].extend(integration(s))
                tables["compound_transients"].extend(compound_transients(s))
            for name,rows in tables.items():write(out/(name+".csv"),rows)
            print(bits,s.name,"complete",flush=True)
    print({k:len(v) for k,v in tables.items()},flush=True)

if __name__=="__main__":main()
