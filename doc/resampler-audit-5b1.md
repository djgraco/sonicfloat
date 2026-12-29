# Stage 5b.1 — legacy resampler characterization

## Scope and reproducibility

Measurements only. Neither `sonic.c` nor `sonic.h` is changed. The
existing 12-tap Hann-windowed sinc and 601-entry coefficient table remain
the legacy reference. The exact 48-bit fractional phase scheduler is
not reverted. The follow-up design work belongs to 5b.2, not this audit.

Source reference for the current DSP is commit
`b0f94339180a539854c9e1db1f09c36f2f4d29cd` (same core as
`3834308b12b5dc2a4fb221c758db3f0efe6de3c1`). The upstream and stage
4a comparisons use `b93885dcb70aae50c6f76b0fe4e0868f029a077e`
and `3641200ea9cae4ba5ec7832501761364c747f2fb`, respectively.

Linux GCC 14.2.0, `-O2 -std=c99 -fPIC -shared`, no fast-math.
Python NumPy 2.3.5 and SciPy 1.17.0. All signals are synthetic diagnostic
signals. Main sample rate 44100 Hz; current builds additionally tested
at 8000, 16000, 22050, 48000, 96000 and 192000 Hz. The old reference
builds cover a selected subset, not the complete current matrix.

To isolate the resampler, set speed=pitch, so speed/pitch=1 and only
rate*pitch acts on the signal. Primary tests use pitch=1 and rate from
0.05 to 20; compound controls also test exact unity products, 4,
and the extremes (approximately 0.0025 and exactly 400). These compound
limits do not represent all practical listening settings. Most probes
use quality=0; designated duplicate cases use quality=1. Writes use 4093
frames and drain output; 257-frame writes are compared separately.

### Metrics

- Single-tone grid: input peak is 0.5 (-6.02 dBFS), normalized
  frequency grid in fractions of the input Nyquist frequency, augmented
  near the ideal band edge and at named audio frequencies. At ratio r,
  the input-referenced ideal stopband begins at Nyquist/r when r>1.
- `main_gain_db` is fitted amplitude of the expected folded tone
  relative to input peak. For downsampling stopband tones this is
  alias gain, not wanted passband response. Actual clock ratio (old
  integer-derived clock or new 48-bit fixed-point clock) is used for
  the fit; nominal folded frequency is also recorded.
- `output_rms_relative_db` includes the entire analyzed signal, relative
  to input sine RMS. `spur_rms_relative_db` is the residual after a
  simultaneous DC/sine/cosine fit, relative to input RMS. A separate
  longer FFT-assisted probe measures the largest residual spectral line.
  These are not standardized THD+N or perceptual metrics.
- A margin of 24 input-equivalent samples is excluded from each end
  of the tone and DC analysis (rounded upwards to output frames,
  at least one frame). Full-output length is always recorded.
  Degenerate folding to DC/Nyquist and near-degenerate cases are marked
  and excluded from normal pass/stop range summaries; their raw
  measurements remain in the CSV.
- Impulse peak, support, span, energy ratio (sum of squared output
  times clock ratio/input energy), centroid and exact zero are
  reported for multiple input positions. The centroid-derived offset
  is diagnostic, not a calibrated phase/group delay measurement.
  Selected example responses also retain all nonzero output sample
  values. Nonintegral phase coverage is limited to tested positions.
- DC amplitude variation and first readable output after single-frame
  writes are measured separately. First-output availability is not a
  complete pipeline or device latency measurement.
- A separate mathematical phase envelope reconstructs the ideal
  lookup-table formula and its linear grid interpolation at 257
  fractional phases and 1001 normalized frequencies; it is not an
  additional measurement of a running stream.

### Counts and integrity

| Build | Tone | Impulse | DC | Startup | Images | Equivalence | Total |
|---|---:|---:|---:|---:|---:|---:|---:|
| Upstream (PCM16) | 650 | 360 | 11 | 11 | 40 | 0 | 1072 |
| 4a float64 | 650 | 360 | 11 | 11 | 40 | 0 | 1072 |
| Current float32 | 1487 | 1120 | 73 | 73 | 40 | 85 | 2878 |
| Current float64 | 1487 | 1120 | 73 | 73 | 40 | 85 | 2878 |

7900 tabulated diagnostic cases or comparisons, plus 136 separately
rendered example impulses, whose CSVs contain individual output samples.
The current builds return exactly the expected rounded length in all
5360 tone/impulse/DC cases; the smaller upstream and 4a matrices have
893 and 415 mismatches respectively (maximum errors 23 and 1 frame
in this specific short, rate-only matrix).

Both precision builds produce exactly equal streams in all 85
within-build equivalence comparisons: isolated quality 0 vs 1, write
block sizes, normalized sample-rate comparisons, and selected equivalent
compound controls. This does not claim that quality or sample rate
has no impact on the separate time-stretch/pitch-period stage. The
32/64 matched tone gain differences are at most 3.331e-7 dB. Residuals
near numerical floors differ more, as expected.

## Measured failure modes

### Insufficient anti-aliasing for r>1

At 44100 Hz, 16 kHz input:

| Effective r | Folded output (Hz) | Main gain relative to input |
|---:|---:|---:|
| 1.5 | 20100 | -0.0113 dB |
| 2 | 12100 | 0.0000 dB |
| 2.01 | 11940 | -0.0124 dB |
| 4 | 19900 | 0.0000 dB |

For all tested nondegenerate tones at exact integral ratios 2, 3,
4, 8, 20 and 400 the current kernel behaves as a raw decimator:
the wanted and folded components are essentially unattenuated.
At r=400 only 1 of 400 consecutive impulse positions survives.

| Effective r | Lost impulses / tested positions (current) |
|---:|---:|
| 2 | 16 / 32 |
| 3 | 22 / 32 |
| 4 | 24 / 32 |
| 8 | 28 / 32 |
| 20 | 38 / 40 |
| 400 | 399 / 400 |

This is explained by the exact integer phase selecting the table's
single nonzero integer sinc tap. At fractional phases the legacy
interpolator spans nearby input samples but does not scale its
low-pass cutoff with the ratio. Both mechanisms permit aliasing.
Stage 4a and upstream's approximate clock can distribute an
impulse over more output samples, but that is not anti-alias
filtering: e.g. rate=20 already loses 16 of 40 positions there.

A proper band-limited decimator need not preserve an impulse's
original peak or duration; the desired behavior is the correct
filtered impulse response for every phase, not arbitrary restoration
of all impulse amplitudes.

### Imaging and high-frequency passband variation

At r=0.5, 20 kHz input produces the desired 10 kHz output at
-2.3713 dB gain, and an image at 12.05 kHz at -12.4364 dB relative
to input amplitude (-10.0652 dBc relative to the wanted tone).
The same high-band error appears for small pitch/rate adjustments:
at r=1.02, 20 kHz input gives 20.4 kHz at -2.3711 dB and
a spur at 19.518 kHz at -12.4370 dB relative to input.

Independent phase-model bounds illustrate why. At phase 0 the
legacy sinc is one nonzero tap, while phase 0.5 attenuates the
upper passband substantially:

| Fraction of input Nyquist | Phase 0.5 gain |
|---:|---:|
| 0.50 | -0.0332 dB |
| 0.75 | -0.1954 dB |
| 0.80 | -0.9110 dB |
| 0.90 | -5.0977 dB |
| 0.95 | -10.6250 dB |

There is also a small DC gain variation: worst measured deviation
about 904.5 ppm (+0.00785 dB). Per-phase gain normalization in a
future filter should be evaluated rather than assumed to be enough
to address imaging or aliasing.

### Phase and startup observations

Current pure rate changes generally first make output readable after
13 input frames; exact-unity products bypass the filter and make
output available after one input frame. The r=400 test first makes
output readable after 200 frames because the rounded output count
must reach one. These are isolated API observations; full streaming
latency is a later stage. The impulse probes identify the legacy
integer-phase centering offset of 5 input samples away from the
boundaries. Do not silently change this timing when introducing
new filters; define the intended alignment explicitly.

## Implications for 5b.2

1. Preserve this legacy mode and the exact clock. Do not fix missing
   impulses by deliberately drifting the phase.
2. First implement an optional corrected Hann-sinc path with cutoff
   related to `min(1,1/(rate*pitch))` in source-Nyquist units.
   A finite transition region is essential: choose explicit passband
   and stopband edges rather than treating an ideal cutoff as an
   achievable brick wall.
3. Filter support must adapt to the transition width and large ratios;
   12 taps alone cannot deliver narrow transitions at strong decimation.
   Compare gain, attenuation, imaging, impulse support and CPU/latency
   before choosing a supported length or multistage approach.
4. Normalize phase gain and define startup, flush padding, group-delay
   compensation, and dynamic ratio transitions. Preserve exact output
   frame count, unity bypass, both native sample precisions and
   integer API compatibility.
5. Keep resampling quality independent of `sonicSetQuality()`.
   Kaiser design and numerical specifications are deferred to 5b.3.
   No quality level, tap count, beta, or default-mode change is
   approved by this measurement report.

## Reproduce

From the repository containing these measurement scripts:

```sh
git worktree add --detach /tmp/sonic-old b93885dcb70aae50c6f76b0fe4e0868f029a077e
git worktree add --detach /tmp/sonic-4a 3641200ea9cae4ba5ec7832501761364c747f2fb
git worktree add --detach /tmp/sonic-5a b0f94339180a539854c9e1db1f09c36f2f4d29cd
mkdir -p /tmp/sonic-5b1/results
cc -O2 -std=c99 -fPIC -shared /tmp/sonic-old/sonic.c -lm -o /tmp/sonic-5b1/upstream.so
cc -O2 -std=c99 -fPIC -shared -DSONIC_SAMPLE_BITS=64 /tmp/sonic-4a/sonic.c -lm -o /tmp/sonic-5b1/stage4a_64.so
for bits in 32 64; do
  cc -O2 -std=c99 -fPIC -shared -DSONIC_SAMPLE_BITS=$bits /tmp/sonic-5a/sonic.c -lm -o /tmp/sonic-5b1/current_$bits.so
done
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 tests/resampler_response_audit.py --out /tmp/sonic-5b1/results --kernel-only
for item in current_32:current current_64:current stage4a_64:stage4a upstream:upstream; do
  name=${item%:*}; kind=${item#*:}
  python3 tests/resampler_response_audit.py --lib /tmp/sonic-5b1/$name.so --name $name --kind $kind --out /tmp/sonic-5b1/results
done
python3 tests/resampler_response_summary.py --results /tmp/sonic-5b1/results
make test-float test-api test-quality
```

The Python scripts are diagnostic tools, not pass/fail quality tests.
A future corrected mode needs its own explicit passband and stopband
test acceptance criteria. No music, speech, listening or subjective
quality evaluation was performed in 5b.1.
