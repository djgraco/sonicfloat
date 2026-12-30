# Stage 5b.4 — extended objective SRC audit

Date: 2026-12-30. Tested DSP commit 8bad0555efa7c271b2b8449ba17db5c8637a4435.
This stage changes **no DSP, public API, mode defaults or quality settings**.
It adds diagnostic scripts and measurements; there is no audible-quality
score and no claim that any measured difference is necessarily audible.

## Method and reference

Adapted the *principles* of Hydrogenaudio's SRC comparisons
(https://src.hydrogenaudio.org/technical: sweep, two-tone difference,
multi-phase impulses, images, phase, isolated-file joins) and Infinite Wave
(https://src.infinitewave.ca/faq.html: 96 kHz to 44.1 kHz, chirp, pulse and
tone). The signals and Python analysis here are independently generated;
they are not the official test scripts/files and do not reproduce the HA
rankings or its full interleaved impulse reconstruction.

Tested Legacy, Hann, HQ and two libsoxr 0.1.3 reference configurations
for both native sample widths. The references use interleaved float32 /
float64 I/O respectively, linear-phase VHQ (28-bit design), flags for
high-precision clock and double calculations; default VHQ bandwidth
(passband_end observed 0.9113283198951663, stopband_begin 1.0), and VHQ
with passband_end 0.95 and stopband_begin 1.0. No PCM conversion. The
ctypes ABI is documented by soxr.h
(https://sources.debian.org/src/libsoxr/0.1.2-2/src/soxr.h).
The reference is only an optional measurement dependency of the scripts,
not of SonicFloat or its build.

Conversions: 96000->44100, 44100->48000, 48000->44100,
48000->24000, 24000->48000. Sonic's resampler changes playback rate,
so isolate it at speed=pitch=1, rate=input_sr/output_sr, and interpret
the output at the new sample rate. The API rate parameter is float32.
Use its exact realized binary value for both engines and analytic time
references; nominal-rate error is separate. E.g. 96->44.1 actually
requests 2.176870822906494 rather than 2.17687074829932:
+0.03427267 ppm ratio error, approximately -0.12338 ms/hour of
nominal-rate playback. This reflects the public control precision,
not phase-accumulator drift. For 44.1->48: -0.01297516 ppm,
+0.04671 ms/hour. Integer and half ratios here are exact.

Run (from the repository root, Linux):

    cc -O3 -fPIC -shared -DSONIC_SAMPLE_BITS=32 sonic.c -o current_32.so -lm
    cc -O3 -fPIC -shared -DSONIC_SAMPLE_BITS=64 sonic.c -o current_64.so -lm
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python tests/resampler_extended_audit.py --lib32 current_32.so --lib64 current_64.so --out results
    python tests/resampler_extended_summary.py results

Requires Python, NumPy, SciPy, libsoxr shared library located via ctypes
(or explicit --soxr PATH). Detailed configuration is in reference_config.csv.
The script asserts finite values and exact fixed-control duration for Sonic,
and reference length within one rounded frame. These are diagnostics, not
Windows runtime tests or extra core dependencies. Use same compiler flags
(no fast-math) when comparing builds. dB values cap at -300 to avoid
log zero; -300 may mean below the reporting floor, not exact equality.

## Test coverage

- 1,800 real steady-tone fits including band edge, folded main and first
  in-band interpolation image where applicable. Fitted DC/sin/cos at the
  actual clock, skip exact DC/Nyquist folds, trim 30 ms per edge.
  Frequency summary reports first measured threshold crossings (grid,
  not exact cutoffs), gain/phase extrema and weakest sampled rejection;
  stop starts at 100.1% lower Nyquist.
- 50 two-tone fits (64.6 and 6998.3 Hz; amplitude 0.5 and 0.125).
  Align using independent 239 Hz phase calibration in input frames.
  Compare to analytic signal at actual output time, report raw and
  corrected null (gain error retained), fit residual (main gain/phase
  removed), and highest projection at a selected harmonic/IMD frequency.
  The latter includes numerical leakage and images: not product THD+N.
- 2,880 windows from linear/log 3 s sweeps at the two primary rate pairs.
  Measure output RMS in stop windows entirely above 105% of lower Nyquist
  and analytic aligned error in pass windows entirely within 80%.
  No claim of -180 dB spectrogram resolution, and no global continuous
  stopband bound. Sweeps and steady-tone image fits complement each other.
- 510 phase-resolved impulses: two phases at r=2, one input phase at r=.5,
  16 sampled fractional centers otherwise (actual phase in CSV). Report
  impulse peak, energy centroid offsets, pre/post energy excluding one
  output frame on either side, max tails beyond +/-1 ms relative to peak.
  Not HA's exact common-grid all-phase FFT; the nonbinary rate is rounded.
- 120 scaled signals (-20 through -600 dB input scaling); compare
  normalized output against original-level render. 80 stereo / headroom
  probes: very weak tone next to a loud signal in the same and separate
  channel and a doubled amplitude test. This separates small standalone
  values from mantissa-limited relative dynamic range.
- 200 round-trip rows (1-5 cycles, two rate pairs, midband and near-edge
  tone profiles). Fit at clock product, compensate one timing offset
  using lowest tone, report both null including and residual excluding
  magnitude/phase changes. A round trip is two conversions. The 95% tone
  intentionally stresses bandwidth tradeoffs, not universal transparency.
- 50 independent-file split tests against continuous resampling. Both
  raw concatenated timing and correctly restarted piecewise clock
  are tested. Sonic block sizes 257 and 4093 also compared in continuous
  mode. Independent files use zero padding and reset phase; not a claim
  of a supported gapless API or a failure of ordinary block streaming.
- 54 combined stretch/pitch/rate sine tests plus 30 synthetic voiced bursts
  and pulses (stereo and two block sizes); check duration, finite output,
  silence isolation, headroom, scaling and pitch. No protected audio.

## Selected actual results (64-bit)

96 kHz -> 44.1 kHz:

| Mode | Max gain error through 95%, dB | Weakest sampled stop gain, dB | Two-tone aligned null, dBFS | Two-tone fit residual, dBFS |
| --- | ---: | ---: | ---: | ---: |
| Legacy | 0.00779 | +0.0482 | -70.65 | -75.61 |
| Hann | 48.2183 | -57.07 | -139.80 | -162.57 |
| HQ | 0.000001151 | -138.77 | -166.00 | -179.11 |
| libsoxr VHQ | 2.95468 | -182.06 | -187.02 | -194.96 |
| libsoxr VHQ95 | 0.00336949 | -182.38 | -187.71 | -193.39 |

The large Hann number is attenuation near the intended band edge, not
passband ripple to 80% (max 0.01307 dB). Default VHQ uses narrower
bandwidth. VHQ95 is a fairer bandwidth comparison, not identical filter
specification. HQ has much better sampled passband flatness than the two
chosen libsoxr presets but libsoxr rejects aliases/images more strongly,
and has a lower residual in the two-tone fit. The numbers are estimates
at specific tested clocks; not a full stopband guarantee or a general
claim of superiority. The 5b.3 modeled worst stop reached -132.81 dB;
the -138.77 dB here is from a finite grid of actual steady signals.

44.1 -> 48 kHz: weakest measured first image relative to input:
Legacy -6.08, Hann -6.30, HQ -138.77, VHQ -182.43, VHQ95 -182.09 dB.
Near source Nyquist, Hann's unity-cutoff interpolation preserves more
edge bandwidth but permits strong images; HQ intentionally guards it.

96 -> 44.1 linear sweep, worst out-of-band window RMS relative to input:
Legacy +0.05, Hann -74.32, HQ -150.52, VHQ -192.02, VHQ95 -196.43 dB.
Here stop windows start above 105% Nyquist, so this is not directly
the same as the sampled-tone worst-stop measurement at 100.1%.

Mean impulse energy-center offset: Legacy -5.005 input frames;
other modes approximately 0. HQ pre/post energy outside +/-1 output
frame 4.69/4.70%; Hann 4.25/4.33%; VHQ95 4.70/4.71%.
Worst tested ringing beyond 1 ms relative to peak: HQ -42.75/-42.73
dBc before/after, VHQ95 -42.28/-42.26, VHQ -47.64/-47.64 approx.
Legacy and Hann had no detectable tails past that margin for this pair.
Longer symmetric ringing is the frequency/time tradeoff, not nonlinear
distortion. The test samples phases rather than every possible phase.

96->44.1->96, five cycles (ten conversions); aligned analytic null:

| Mode | Midband (up to 65%) dBFS | Near-edge (95%) dBFS |
| --- | ---: | ---: |
| Legacy | -46.02 | -19.39 |
| Hann | -89.24 | -20.00 |
| HQ | -151.62 | -137.33 |
| VHQ | -114.01 | -20.29 |
| VHQ95 | -129.68 | -66.60 |

After fitting each tone independently the midband residual is HQ
-172.35 dBFS, VHQ -181.40 and VHQ95 -185.33 dBFS. A smaller null with
uncompensated amplitude error does not imply less noise/distortion:
HQ retains amplitude particularly well in these profiles, while VHQ
has lower non-main residuals. Bandwidth differences accumulate across
multiple conversions; no audible comparison is claimed.

All modes retain very small standalone floating-point values; test
scaling reaches -600 dB. At -200 dBFS superimposed on a loud tone,
float64 HQ reconstructed the weak component with -101.35 dB relative
delta error, float32 +31.39 dB (rounding dominates). In the separate
channel the weak component is retained. Headroom x2 produces >0 dBFS
without PCM clipping in the measured case. These are precision probes,
not real-world dynamic range claims.

## Findings for subsequent work

All 30 continuous Sonic resampling block comparisons are bit-exact,
and all 30 compound-transient block comparisons in the tested cases
are bit-exact. All 54 stretch/pitch/rate sine and 30 burst/pulse cases
had exact rounded length, finite data, and the sine tests preserve
the silent channel exactly. The largest observed pitch test error
was about 417 ppm at speed=1.2, pitch=0.8, rate=0.9, nearly identical
for Legacy, Hann and HQ: this is a full stretch-path observation,
not the fixed resampling clock error. Assess separately with the
time-stretch algorithm; the new resampler is not a cure for all sonic
artifacts.

In the 96->44.1 file split test, restarting at the second file changes
timing by 0.19093 output frames; HQ's independent-file join has a
restart-corrected peak error about -36.27 dBFS. In the corresponding
continuous stream the peak error at that region is -163.27 dBFS.
Similar independent-file boundary artifacts appear with both
libsoxr presets. Keep one stream alive for continuous processing.
Stage 5c should specify phase continuity, behavior of parameter
automation, boundaries, flush/reset and latency compensation rather
than hiding these measured differences. No dynamic changes were
redesigned here.

HQ remains opt-in; Legacy remains default. 5d performance profiling
and optimizations are still pending. No new filter redesign in 5b.4.
