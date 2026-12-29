#!/usr/bin/env python3
"""SonicFloat 5a: deterministic comparative signal measurements (Python/NumPy/SciPy).
Licensed under Apache-2.0. Build each implementation with -O2 -fPIC -shared
and pass its .so path. See README for exact source commits and commands.
No correctness thresholds are inferred from the spectral metrics.
"""
import argparse
import csv
import ctypes as C
from pathlib import Path
import numpy as np
from scipy.io import wavfile
from scipy import signal
from scipy.optimize import minimize_scalar

SR = 44100
N = SR * 3
BLOCK = 257
T = np.arange(N, dtype=np.float64) / SR
SPEEDS = [0.05, 0.1, 0.25, 0.5, 0.95, 0.98, 1.0, 1.01, 1.02, 1.05, 1.5, 2.0, 3.0, 10.0, 20.0]
CONTROLS = [(s, 1., 1.) for s in SPEEDS] + [
    (1., 0.5, 1.), (1., 0.917004, 1.), (1., 1.0905077, 1.),
    (1., 2., 1.), (1., 1., 0.5), (1., 1., 0.98),
    (1., 1., 1.02), (1., 1., 2.), (0.8, 1.2, 1.1)]
# Full matrix for core signals, practical subset for long/noisy test inputs.
PRACTICAL = [(s, 1., 1.) for s in [0.25, 0.5, 0.95, 0.98, 1., 1.01, 1.02, 1.05, 1.5, 2., 3.]] + CONTROLS[-9:]
DB_FLOOR = -300.

def db(x):
    return float(20*np.log10(max(float(x), 1e-15)))

def rms(x):
    return float(np.sqrt(np.mean(np.square(x)))) if x.size else 0.

def synth():
    rng = np.random.default_rng(20261229)
    tone = 0.5*np.sin(2*np.pi*220*T)
    tones = (220., 713., 1879.)
    multi = sum(0.15*np.sin(2*np.pi*f*T+0.2*i) for i,f in enumerate(tones))
    impulse = np.zeros(N)
    impulse[N//2] = .8
    noise = rng.uniform(-.45, .45, N)
    return {
        "silence": (np.zeros(N), None, CONTROLS),
        "tone220": (tone, [220.], CONTROLS),
        "tone997": (.5*np.sin(2*np.pi*997*T), [997.], PRACTICAL),
        "tiny": (tone*2e-8, [220.], CONTROLS),
        "headroom": (4*tone, [220.], CONTROLS),
        "multitone": (multi, list(tones), PRACTICAL),
        "impulse": (impulse, None, PRACTICAL),
        "noise": (noise, None, PRACTICAL),
        "stereo": (np.column_stack((multi, np.zeros(N))), None, PRACTICAL),
        "stereo_ratio": (np.column_stack((tone, -tone*2e-8)), None, PRACTICAL),
    }

class Sonic:
    def __init__(self, path, upstream=False):
        self.lib = C.CDLL(str(Path(path).resolve()))
        self.upstream = upstream
        L = self.lib
        def fn(name, args, restype):
            f = getattr(L, name)
            f.argtypes, f.restype = args, restype
            return f
        self.create = fn("sonicCreateStream",[C.c_int,C.c_int],C.c_void_p)
        self.destroy = fn("sonicDestroyStream",[C.c_void_p],None)
        self.flush = fn("sonicFlushStream",[C.c_void_p],C.c_int)
        self.available = fn("sonicSamplesAvailable",[C.c_void_p],C.c_int)
        self.bits = 16 if upstream else fn("sonicGetSampleBits",[],C.c_int)()
        self.setters = [fn("sonicSet"+k,[C.c_void_p,typ],None)
                        for k,typ in [("Speed",C.c_float),("Pitch",C.c_float),("Rate",C.c_float),("Quality",C.c_int)]]
        dtype, ctype, api = (np.float32,C.c_float,"Float") if upstream else (np.float64,C.c_double,"Double")
        self.dtype, self.pointer = dtype, C.POINTER(ctype)
        self.write = fn("sonicWrite"+api+"ToStream",[C.c_void_p,self.pointer,C.c_int],C.c_int)
        self.read = fn("sonicRead"+api+"FromStream",[C.c_void_p,self.pointer,C.c_int],C.c_int)

    def render(self, x, speed, pitch, rate, quality, block=BLOCK):
        x = np.ascontiguousarray(x, dtype=self.dtype)
        if x.ndim == 1: x = x[:,None]
        channels = x.shape[1]
        s = self.create(SR,channels)
        if not s: raise RuntimeError("create failed")
        out = []
        buf = np.empty((1024,channels),dtype=self.dtype)
        def drain():
            while (n := self.available(s)) > 0:
                got = self.read(s,buf.ctypes.data_as(self.pointer),min(n,len(buf)))
                if not 0 < got <= len(buf): raise RuntimeError("read failed")
                out.append(buf[:got].copy())
        try:
            for setter,value in zip(self.setters,(speed,pitch,rate,quality)): setter(s,value)
            for i in range(0,len(x),block):
                b = x[i:i+block]
                if not self.write(s,b.ctypes.data_as(self.pointer),len(b)): raise RuntimeError("write failed")
                drain()
            if not self.flush(s): raise RuntimeError("flush failed")
            drain()
            return np.concatenate(out).astype(np.float64) if out else np.empty((0,channels))
        finally:
            self.destroy(s)

def interior(y):
    # For spectral stats remove 100 ms from both ends, or 20% each
    # for very short outputs. Full length always counts for length and peaks.
    trim=min(SR//10,len(y)//5)
    return y[trim:len(y)-trim] if trim else y

def peak_freq(y,target):
    # Hann-windowed FFT locates the dominant local tone. Refine the maximum
    # of the windowed Fourier transform in continuous frequency to avoid
    # bin interpolation error masquerading as distortion.
    if len(y)<32 or not np.any(y): return np.nan
    w=np.hanning(len(y))
    yw=w*y
    spec=np.abs(np.fft.rfft(yw))
    f=np.fft.rfftfreq(len(y),1/SR)
    candidates=np.flatnonzero((f>=target*.8)&(f<=target*1.2))
    if not len(candidates): return np.nan
    k=int(candidates[np.argmax(spec[candidates])])
    if k==0 or k==len(spec)-1: return float(f[k])
    t=np.arange(len(y))*(2*np.pi/SR)
    bw=SR/len(y)
    def cost(freq):
        a=np.dot(yw,np.cos(t*freq))
        b=np.dot(yw,np.sin(t*freq))
        return -(a*a+b*b)
    opt=minimize_scalar(cost,bounds=((k-1)*bw,(k+1)*bw),
                        method="bounded",options={"xatol":1e-10})
    return float(opt.x)

def components(y, freqs):
    t=np.arange(len(y))/SR
    A=np.column_stack([np.ones(len(y))]+[v for f in freqs for v in (np.sin(2*np.pi*f*t),np.cos(2*np.pi*f*t))])
    coef=np.linalg.lstsq(A,y,rcond=None)[0]
    return A[:,1:]@coef[1:], y-A@coef

def spectral(y, freqs, unity=False):
    # Cap spectral analysis at a central 2-second steady-state window.
    # Overall peak, support, length and RMS are still measured in full.
    if len(y)>2*SR:
        k=(len(y)-2*SR)//2
        y=y[k:k+2*SR]
    fits=list(freqs) if unity else [peak_freq(y,f) for f in freqs]
    if not all(np.isfinite(f) for f in fits): return {}
    fundamental,res=components(y,fits)
    nominal,nomres=components(y,freqs)
    d={"measured_hz":fits[0], "nominal_hz":freqs[0],
       "residual_dbc":db(rms(res)/max(rms(fundamental),1e-300)),
       "residual_nominal_dbc":db(rms(nomres)/max(rms(nominal),1e-300)),
       "fundamental_rms_dbfs":db(rms(fundamental))}
    # Harmonic projection is a diagnostic: residual also includes modulation,
    # non-harmonic spurs, and frequency drift. Not a calibrated THD meter.
    if len(fits)==1:
        f=fits[0]; harmonics=[h*f for h in range(2,11) if h*f<SR/2]
        if harmonics:
            hfit,_=components(res,harmonics)
            d["harmonics_2_10_dbc"]=db(rms(hfit)/max(rms(fundamental),1e-300))
    return d

def measure(x,y,freqs,params,kind):
    speed,pitch,rate=params
    expected=int(np.floor(len(x)/(float(np.float32(speed))*float(np.float32(rate)))+.5))
    result=dict(frames_in=len(x),frames_out=len(y),expected_frames=expected,
                duration_error_frames=len(y)-expected,finite=int(np.isfinite(y).all()),
                peak_dbfs=db(np.max(np.abs(y))) if y.size else DB_FLOOR,
                rms_dbfs=db(rms(y)),zero_count=int(np.count_nonzero(y==0)),
                over_0dbfs=int(np.count_nonzero(np.abs(y)>1.0)))
    if not len(y) or not np.isfinite(y).all(): return result
    yc=interior(y[:,0])
    if freqs is not None and np.max(np.abs(yc))>0:
        result.update(spectral(yc,[f*float(np.float32(pitch))*float(np.float32(rate)) for f in freqs], speed==pitch==rate==1.0))
        # Compare gain over the steady-state section, rather than zero-padded tail.
        result["steady_gain_db"]=db(rms(yc)/max(rms(x),1e-300))
    if kind=="impulse":
        mag=np.abs(y[:,0])
        idx=np.flatnonzero(mag>1e-8)
        result["impulse_nonzero"]=len(idx)
        result["impulse_span_frames"]=int(idx[-1]-idx[0]+1) if len(idx) else 0
        result["impulse_peak_index"]=int(np.argmax(mag))
        result["impulse_energy_db"]=db(np.linalg.norm(mag))
    if kind=="noise":
        f,p=signal.welch(yc,SR,nperseg=min(2048,len(yc)))
        result["noise_high_low_db"]=float(10*np.log10(max(np.sum(p[f>=10000]),1e-300)/max(np.sum(p[(f>=300)&(f<5000)]),1e-300)))
    if kind.startswith("stereo"):
        result["right_peak_dbfs"]=db(np.max(np.abs(y[:,1])))
        if kind=="stereo_ratio":
            result["stereo_ratio_error_dbc"]=db(rms(y[:,1]+2e-8*y[:,0])/max(rms(y[:,0])*2e-8,1e-300))
    return result

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--lib",required=True)
    p.add_argument("--name",required=True)
    p.add_argument("--csv",required=True)
    p.add_argument("--speech",type=Path)
    p.add_argument("--listening",type=Path)
    p.add_argument("--upstream",action="store_true")
    p.add_argument("--refresh-spectral",action="store_true",help="Recompute only spectral fields in an existing CSV from the same matrix")
    args=p.parse_args()
    sonic=Sonic(args.lib,args.upstream)
    inputs=synth()
    if args.speech:
        sr,speech=wavfile.read(args.speech)
        if sr!=SR: raise ValueError("Speech must be 44100 Hz")
        speech=speech.astype(np.float64)
        speech=speech*(.75/max(np.max(np.abs(speech)),1e-300))
        inputs["speech"]=(speech,None,PRACTICAL)
    rows=[]
    if args.refresh_spectral:
        with open(args.csv,newline="") as f: rows=list(csv.DictReader(f))
        for row in rows:
            x,freqs,_=inputs[row["signal"]]
            if freqs is None: continue
            params=tuple(float(row[k]) for k in ("speed","pitch","rate"))
            y=sonic.render(x,*params,int(row["quality"]))
            if len(y)!=int(row["frames_out"]): raise RuntimeError("Refresh output length mismatch")
            m=measure(x,y,freqs,params,row["signal"])
            for k in ("measured_hz","nominal_hz","residual_dbc","residual_nominal_dbc","fundamental_rms_dbfs","harmonics_2_10_dbc"):
                row[k]=m.get(k,"")
        print(args.name,"refreshed spectral metrics",len(rows),flush=True)
    for kind,(x,freqs,controls) in (() if args.refresh_spectral else inputs.items()):
        # Legacy API converts input to PCM16 with no headroom guarantee.
        # Do not feed out-of-range values to its float -> short conversion.
        if args.upstream and kind=="headroom": continue
        for q in (0,1):
            for speed,pitch,rate in controls:
                # Earlier versions cannot represent sub-frame overlap at very
                # low sample rates/extreme compound settings; this matrix uses
                # ordinary 44.1 kHz and separate controls.
                # stdout reports progress in case a reference fails.
                y=sonic.render(x,speed,pitch,rate,q)
                rows.append(dict(implementation=args.name,bits=sonic.bits,signal=kind,
                                 quality=q,speed=speed,pitch=pitch,rate=rate,
                                 **measure(x,y,freqs,(speed,pitch,rate),kind)))
                if kind=="speech" and args.listening and pitch==rate==1 and speed in (.5,.98,1.02,2.0):
                    args.listening.mkdir(parents=True,exist_ok=True)
                    wavfile.write(args.listening/f"{args.name}_q{q}_speed{speed:g}.wav",SR,y.astype(np.float32))
        print(args.name,kind,len(rows),flush=True)
    keys=list(dict.fromkeys(k for r in rows for k in r))
    with open(args.csv,"w",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=keys);writer.writeheader();writer.writerows(rows)

if __name__=="__main__":
    main()
