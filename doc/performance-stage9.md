# Stage 9: exact DSP performance

Baseline: `52c4b125e7009879e0275ff4df5895b6af058d95` (floating-point).

## Scope

Keep PICOLA and its AMDF period selection, sample math, filter kernels,
normalization, lookahead, Q16.48 cursor, duration, stream and cutoff-release
contracts. This is a performance change, not a new quality setting or
altered stretch algorithm. No public API, mode, default, heap allocation
or build workflow is added.

Two narrowly scoped changes:

- Evaluate four adjacent AMDF periods together. Each period retains its
  original ordered absolute-difference sum, division and sequential min/max
  comparisons (including equal-score tie-breaking). The original scalar
  loop handles remainders.
- In Hann/HQ, a processing call with an integer or half-integer Q16.48
  step can repeat at most two fractions, including a nonzero carried phase.
  Reuse their exact unnormalized double weights and ordered sum at the
  target cutoff, without phase quantization or changing support. Apply
  each weight to actual samples in original tap order. Mono/stereo use
  independent accumulators. The direct evaluator handles every other
  fraction schedule, non-target cutoff during a release, short calls and
  radii above 512 samples. The cache is call-local, at most 2 * 1025
  doubles plus metadata (~16 KiB stack); no persistent state or heap
  allocation. The static-arena build does not use this cache.

On compilers reporting normal precision for double expressions and without
detected fast-math, the fast paths are enabled. Otherwise the scalar path
is used. A diagnostic build with SONIC_REFERENCE_DSP disables both. This
is a compile-time fallback, not a new user option.

## Local measurements

Linux workspace, GCC 14.2, x86-64, synthetic mixed periodic/noise signals,
48 kHz, predominantly stereo, 1024-frame writes, native float32/64,
`-O2`, identical baseline and candidate build flags. gprof on baseline
float32 at speed 0.8, quality 1, legacy rate 1 identified 96.93% sampled
self time in AMDF search. HQ pitch 1.122462 had 99.23% in HQ interpolation.
These describe the chosen workloads, not every use case.

Three alternating baseline/candidate rounds, one CPU affinity, median
process CPU time, including stream lifecycle, writes, reads and flush
(excluding input generation). Ratio = stage 8 CPU time / stage 9 CPU time:

| Workload | float32 | float64 |
|---|---:|---:|
| Stretch 0.8, quality 0 | 1.56x | 2.09x |
| Stretch 0.8, quality 1 | 1.79x | 3.69x |
| Stretch 1.75, quality 1, mono | 2.05x | 3.66x |
| HQ rate 2 | 13.56x | 11.88x |
| HQ rate 0.5, mono | 11.17x | 9.57x |
| HQ rate 1.5 | 11.38x | 11.91x |
| HQ changing rate, release=240 | 2.49x | 2.22x |
| HQ 1.5, six channels | 3.91x | 4.18x |
| Hann rate 2 | 4.64x | 3.92x |
| Hann rate 0.5, mono | 3.52x | 7.11x |

Arbitrary pitch 1.122462 (approximately +2 semitones) stays on direct FIR
evaluation. Its initial three-round ratio was 0.87x/1.03x. A separate
eight-pair check at twice the input length, alternating two CPU affinities,
gave median paired ratios 1.056x/1.017x, with substantial run-to-run
variation. Do not treat either result as a guaranteed speedup or a
repeatable slowdown. Small/fast cases are especially sensitive to host
variation. These are local Linux measurements, not MSVC/x86/x64 benchmarks,
nor real-time latency or listening tests.

## Exactness and regression

Independent diagnostic wrappers compare the stage-8 stream and AMDF outputs
to the optimized build and its SONIC_REFERENCE_DSP fallback. At each native
precision, 240 direct AMDF probes compared winning period and exact double
min/max values, and 198 audio stream profiles compared each emitted sample
byte and observable per-write state (output counts, timing queries, pending
frames, lookahead, flush). Across both precisions: 480 AMDF probes and 396
audio profiles agreed exactly; all stream operations succeeded. Profiles
include legacy/Hann/HQ, both stretch qualities, constant and changing
parameters, integer/half-integer and arbitrary steps, smoothing,
mono/stereo/multichannel, small/large write chunks, multiple sample rates,
impulses, silence, DC, headroom and tiny signals.

The permanent dynamic test also compares a single-frame feed to large
writes with the same control boundaries for both centered FIR modes,
smoothing off and on, including a carried nonbinary fraction and cutoff
release. This tests that any available cache hit does not affect output.
The original reference FIR, memory allocation, queue, duration and quality
suites remain in place. Exactness is tested for the stated local compiler
configuration; it is not an unlimited proof about every compiler option,
platform, or signal.

The measurement archive contains the full timings, identity cases, source
patch, reproducible diagnostic scripts, and local test logs. Windows
validation and CI are separate.
