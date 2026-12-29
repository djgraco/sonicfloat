# Stage 5b.2 — optional adaptive Hann resampler

The default remains Legacy, with the original 12-tap kernel and phase
alignment. Select the new mode with
`sonicSetResamplerMode(stream, SONIC_RESAMPLER_HANN)` (returns 1 on success);
`sonicGetResamplerMode` reports the selection. This is separate from the
AMDF pitch-period search quality (0/1). A change of resampler mode is accepted
only before input, after reset or after successful flush; finalized output
can remain queued. Selecting the current mode is a no-op on a healthy stream.

## Design

For effective rate r = rate * pitch, set radius H = 32 * max(1, r) input
frames and normalized cutoff c = 1 for interpolation, 0.90/r for
decimation. (c=1 is the input Nyquist.) For each output phase t,
the weight at input index k is

    sinc(c*(k-t)) * (0.5 + 0.5*cos(pi*(k-t)/H)), |k-t| <= H

where sinc(x) = sin(pi*x)/(pi*x). Divide the weighted sample sum by the
full weight sum for every phase. This gives unity DC gain in the interior.
Use a Q16.48 phase accumulator, double coefficient and sample accumulation,
and native float32/64 storage. The filter uses sin/cos recurrences rather
than a ratio-specific coefficient table. No external DSP dependency or
PCM conversion. Constant effective unity bypasses the FIR entirely.

The Hann FIR is centered on the intended input timestamp (including frame
0 with zero extension), rather than using a forward window with implicit
offset. Retain up to ceil(H) consumed frames and wait for ceil(H) future
frames. On flush, allow virtual zeros outside the available buffer; the
fixed-control duration contract still rounds input/(speed*rate). History
does not count as unread data. The original WSOLA/time-stretch processing
and its pitch search are unchanged.

## Measurements

Linux GCC -O3, 32- and 64-bit native builds; compare against the pre-change
5b.1 builds. Run tests/resampler_hann_audit.py with --lib32 --lib64, optional
--old32 --old64, and --out (NumPy/SciPy). The audit excludes support at both
clip ends from tone/DC fits. Frequency response is not a continuous
worst-case bound. For 44.1 kHz, float64, rate=2, tone at 16 kHz folds to
12.1 kHz: main gain Legacy 0 dB; Hann -109.63 dB. At 20 kHz: 0 vs
-113.80 dB. At 8 kHz in-band: 0 vs +0.00024 dB. At 90% of destination
Nyquist the Hann filter is -6.02 dB; at 95%, -48.22 dB. The cutoff trades
some top-end bandwidth for alias rejection.

At rate=0.5, 20 kHz input: main gain -2.376 vs -0.016 dB; integrated
non-main residual relative to main -10.06 vs -54.62 dB. This residual
includes imaging and other fit residual, not solely the strongest image.
DC deviation in the tested interior was <=904.49 ppm Legacy, 0 ppm Hann
for the exact binary DC value 0.25. At rate=2, both input phases are
represented by Hann; Legacy discards one. At rate=20 all 20 phases give
nonzero Hann output; only one survives Legacy. At rate=400, all 11 sampled
phases survive Hann; none of those 11 survives Legacy. This does not imply
impulse peak preservation, nor exhaustive proof for rate=400.

The audit contains 444 tone fits, 48 DC results, 184 impulse results,
48 streaming/quality comparisons, and 44 startup probes. All renders
assert rounded duration and finite samples. Streaming comparison is
bit-exact across tested block sizes and AMDF qualities for pure resampling.
The 24 Legacy render comparisons with the previous binaries are bit-exact.

At 44.1 kHz, rate=0.5 first output after 33 input frames (Legacy 13),
rate=2 after 65 frames (Legacy 13), rate=20 after 641 frames (Legacy 13),
unity after one frame in both modes. This is resampler-only startup,
not total WSOLA or player latency. The input-domain half support at
r=400 is 12,800 frames; memory and CPU requirements can be higher than
Legacy, especially with very many channels or low static-memory budgets.

## Regression and boundaries

`make test-resampler` checks the centered filter against a direct
sin/cos reference including clip boundaries, both native sample widths,
extreme products 0.0025 and 400, compound controls, exact output duration,
block equivalence, unity bypass, mode API, and a dynamic transition smoke
test. `make test-quality` now tests both modes, 360 cases per precision.
Existing core, upstream, C++/internal, mixed precision and allocation
tests remain. The Windows matrix includes the new test.

Dynamic rate/pitch changes still reset the phase as before. In Hann,
if support grows mid-segment, missing older history is zero-extended.
The test only verifies safe progress/flush, not gaplessness or exact
automation timing. Mode changes in an active segment are rejected.
Tests do not establish parity with libsoxr or an audibly transparent
filter at all ratios. Kaiser window, further bandwidth/rejection design,
listening tests, full variable-rate/latency contract and performance
optimization remain separate work.
