# Stage 5c.1: phase continuity, history and variable-rate drain

Baseline: stage 5b4, commit aa5f05fc92d6dd7ea3300b997f688a9be377cfd2.
No FIR coefficients, cutoff, window, accumulator precision or constant-ratio
duration policy changed. Legacy remains the default; pitch-search quality
remains independent of resampler mode.

## Streaming contract

- The relative Q16.48 phase, including integer decimation debt, survives
  rate/pitch setters. The next already-scheduled sample center is preserved;
  subsequent increments use the current rate*pitch. Changing either setter
  does not reprocess output already generated. Queued post-stretch input uses
  the ratio in effect at its next processing call. This is not a sample-timed
  automation API or a ramp/crossfade of filter coefficients.
- Hann and HQ start with a bit-exact immediate unity bypass. Once centered
  filtering has run, the FIR path stays active until flush/reset, even at
  unity, to avoid stranding pending samples or losing the clock.
- Set sonicSetResamplerHistoryFrames(s, frames) before writing (or after
  successful flush/reset). Range 0..76800, default 0. No effect on Legacy.
  The setting persists across reset and format changes. Storage grows on
  demand; it is not a preallocation or a real-time allocation guarantee.
  For planned maximum effective ratio R=rate*pitch, choose at least
  ceil(32*max(1,R)) for Hann or ceil(192*max(1,R)) for HQ. The filter
  always retains at least its current radius when active. At initial unity,
  a nonzero reserve retains unscaled post-stretch audio without delaying or
  modifying the bypass samples. The available past at real start-of-stream
  or beyond the retained history is zero-extended. With the default reserve,
  increases in radius can still lose older history. A reserve of 4096 stereo
  frames holds 32 KiB of float32 or 64 KiB of float64 samples, excluding
  additional support, capacity slack and other buffers.
- sonicGetResamplerLookahead gives nominal future FIR support in post-stretch
  input frames at the current effective ratio: 12 for active Legacy,
  ceil(radius) for active Hann/HQ, zero for inactive unity bypass.
  It is not the overall time stretch + resampler latency or a guarantee of
  output availability. sonicGetPendingResamplerFrames excludes past history.
- Once a variable segment has no pending time-stretch input, flushing emits
  exactly the scheduled centers strictly before the real end of the pending
  post-stretch data, using the final effective ratio for subsequent steps.
  The count is computed using exact split-word integer arithmetic rather
  than floating rounding, then the FIR queue is drained directly (no
  synthetic input block through time stretching). Legacy supplies its own
  FIR lookahead; centered filters use implicit zeros. Flush still ends the
  segment, reset discards it; neither operation carries history into a new
  segment. Fixed-settings flush still uses its existing rounded duration
  contract. With pending time-stretch input, variable duration remains
  approximate.

## Validation

- make test, test-float, test-quality, test-api, test-resampler, test-dynamic
  compile and run the existing and new regression suites.
- New dynamic C test: both native precisions, all three modes, via both
  rate and synchronized pitch+speed changes. Independent absolute input
  cursor with binary-exact steps, direct Hann/Kaiser evaluation at sampled
  centers, interior DC, unity bypass, pending counts, history API,
  flush after final ratio change, and phase debt past the end. Legacy
  cases check count and clock, not the waveform against a centered FIR.
- The independent comparison script tests against the stage 5b4 core.
  Compile both cores with identical GCC flags (e.g. -O2 -shared -fPIC
  -DSONIC_SAMPLE_BITS=32/64) and name the libraries before_32.so,
  before_64.so, after_32.so, after_64.so in a directory.
  Run python tests/resampler_dynamic_audit.py BUILD_DIR RESULTS_DIR.
  288 comparisons, including both reserve settings and varied block sizes:
  every output block exactly bit-identical. 24 DC-transition measurements:
  enabling a sufficient reserve removes the missing-past DC error in the
  measured transitions 1->8 and 0.5->8. At HQ 1->8, the first sample went
  from about 0.140234375 (baseline, input DC=0.25) to exactly 0.25 with
  reserve; the zero-reserve default still has the old missing-past behavior.
- Dynamic centered direct-reference max absolute error: Hann float32
  1.471349e-8, float64 1.054712e-15; HQ float32 1.483115e-8,
  float64 9.726942e-14. Interior DC error exactly zero in these tests.
- GCC AddressSanitizer and UndefinedBehaviorSanitizer dynamic suite:
  both precisions passed; leak detection disabled because LeakSanitizer
  cannot run in this sandbox. These tests do not establish exhaustive
  absence of allocation or timing defects.
- Windows x86/x64, float32/64 workflow includes the new dynamic C test
  and API linkage tests. See run results for this commit.

## Remaining work

5c.2: define input-time parameter scheduling, exact duration accounting with
pending time stretch, total latency and transition smoothing; inspect impact
on transients and stream boundaries. No continuous/gapless guarantee across
flush/reset. No claim that an abrupt rate jump is inaudible.

5d: profile, then reduce buffer moves and allocation cost (particularly
with an enlarged history reserve), investigate coefficient/tap evaluation
and SIMD without weakening measured quality, float64, or supported
platforms. The direct drain is a targeted removal of needless flush work,
not a complete performance optimization.
