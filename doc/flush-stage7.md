# Stage 7: terminal stretch and FIR drain

Baseline: `c9ec67d55706829e1524f8e6460977caf2a96111` (`floating-point`).

## Contract

The ordinary PICOLA schedule, pitch detector, overlap-add ramp, quality settings,
pre-FIR clock and all resampling filters are unchanged. During an audio flush:

- If original input is pending, retain the existing copy/overlap schedule for
  the terminal output. Provide zero extension for AMDF analysis only and map
  unavailable audio-source indices onto an estimated final period of real input.
  The extra period estimate uses only real samples. If too little input is
  available for a valid AMDF search, use an available previous period or the
  whole fragment. The mapping is active only during terminal generation.
- Drain the FIR separately and count sample centers using the actual Q16.48
  cursor. FIR zero-extension remains convolution support, not a new source of
  time-stretch input. Pure resampling has the same output as the baseline for
  the tested configurations.
- If the original time-stretch queue is already empty, do not manufacture
  further time-stretched frames to reach the nominal fixed or variable target.
  Emit at most the real pending FIR centers and any previously queued output.
  The duration query predicts that same available output, not the missing frames.
- Preserve the existing optional spectrogram path and public API. If terminal
  DSP fails, previously available output remains readable; reset before reuse.

## Limits and regression coverage

A real period can be repeated or partially omitted by the existing time-stretch
schedule. This is not a guarantee of exact final input sample, transient
preservation, continuity at every splice, or perceptually transparent output.
A shortfall is preferable to silent manufactured frames after the raw queue is
exhausted; it is now possible at fixed settings as well. This intentionally
changes the fixed-length contract in that specific case. Changing effective
FIR ratio with pending original input remains approximate.

`duration_dynamic_test` adds 112 constant stereo DC cases per FIR mode and
precision (short inputs down to one frame), plus a fixed-tempo empty-tail case.
`float_quality_test` still requires correct duration when real stretch input
remains or there is a pure SRC path; otherwise it requires the exact queue
forecast and no excess output, and logs measured shortfalls. `heap_lifecycle_test`
adds failure injection for terminal-only allocation with unread previous output.

Diagnostic comparison against the baseline includes matched-tone residuals,
DC integrity, final marker behavior, varying tempo, pure SRC identity, and
combined stretch+SRC prefix identity. Synthetic tests are not a substitute for
listening to actual speech and transient endpoints. Windows x86/x64 CI and
perceptual acceptance are outstanding for this candidate.
