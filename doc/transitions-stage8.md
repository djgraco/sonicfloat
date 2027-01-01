# Stage 8: optional bandwidth-release smoothing

Baseline: `3790a22d7e0f60eaf44953929d790a808a8a8d30` (`floating-point`).

## Scope

Keep ordinary PICOLA, all three reference kernels at fixed settings, their
phase clock, support radius, pending queues, duration and flush contract.
Avoid introducing a new timing policy or modifying the natural character of
Sonic's stretch algorithm. Actual pitch/speed/rate setters remain immediate
under the existing buffered-input contract. A rate step is not made into a
pitch glide. Remaining sample-timed automation is not implied by this API.

For centered Hann/HQ only, `sonicSetResamplerSmoothingFrames(stream, frames)`
configures a smoothstep cutoff-release ramp over emitted output frames:

- 0 (default): disabled, unchanged output. 1: immediate. Range 0..65536.
- If a new target cutoff is lower than the last emitted value, use it
  immediately. This avoids deliberately using a cutoff above the current
  target with a potentially unsafe new downsampling ratio.
- If the target is higher, move from the last emitted cutoff to the target
  with `3t²−2t³`, reaching the exact target at the configured frame count.
  A further change retargets from the actual previous cutoff. A setter or
  a write without emitted frames does not advance/restart the transition.
- The current-ratio support radius, Q16.48 phase increment and every sample
  center are unchanged. No extra lookahead or buffer allocation; this is a
  cutoff-only ramp (not a crossfade between two full variable-radius FIRs).
  Additional trigonometric evaluations occur during the ramp; steady-state
  cost has not been exhaustively benchmarked. Stage 9 is for profiling.
- First active filter in a new segment starts immediately at its target.
  Flush completes the segment and reset/format changes clear the transition
  state; the configured option persists. Same segment-boundary rules as
  `sonicSetResamplerMode`; getters return 0 for NULL. Legacy ignores it.
- A faster downsampling step still narrows immediately; a step in actual
  pitch/rate may remain audible. The opening cutoff colorizes the first
  few output milliseconds, and transient stopband peaks can change even
  though cutoff never deliberately exceeds the target. No guarantee of
  click-free, alias-free, or perceptually transparent parameter automation.

For 48 kHz output, 240 frames correspond to 5 ms, 480 to 10 ms. Choose the
frame count for the actual host's output sample rate. Enable only if the
measured effect is desired; this experiment is deliberately off by default.

## Independent validation

The existing conformance tests keep running with the default. The added
`release_smoothing` conformance runs with both Hann/HQ, rate and synchronized
pitch/speed controls, float32/64, direct independent FIR taps and a separate
absolute phase schedule. It verifies rapid retarget, emitted/pending counts,
interior DC, flush forecast, reset and fixed-ratio behavior after reset.
The existing C++ test exercises the new symbols and SONIC_INTERNAL aliases.

Comparison scripts use synthetic quadrature tones and other generated signals.
144 mixed constant/dynamic profiles were bit-identical to the stage-7 library
with smoothing disabled; enabling smoothing preserved queue timing in all
144. 54 pure SRC partition comparisons were bit-identical with unchanged
parameter boundaries; 1 output frame of smoothing matched disabled.
180 widening-bandwidth measurements (64, 240, 480 frames) reduced peak
quadrature-envelope jumps; median after/before 0.0962. These are not a speech
listening test. The changed cutoff returns exactly to the reference waveform
once the release finishes in these profiles. All 36 out-of-band tone probes
had higher peak values during release, with absolute maxima changing from
4.40e-5 to 7.37e-5 for Hann and 1.40e-8 to 2.37e-8 for HQ (nominal full scale 1,
input amplitude .5). This is a peak envelope probe, not a general aliasing
or spectral guarantee. The feature remains experimental and opt-in.
