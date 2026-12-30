# Stage 5c.2a: variable tempo accounting and stream timing queries

Baseline 5c.1: abf6d8f8997d569e9b0aca7a60655df518b72df3.
No filter coefficients, windows, precision, phase increments or constant
parameter duration/flush behavior changed.

## Contract

- A real write adds N/(speed*rate) to a compensated double-precision
  duration ledger. Constant settings retain the existing cumulative
  input-count formula, including its rounding. Earlier finalized but
  unread output is tracked separately.
- If the effective FIR ratio rate*pitch is constant across processing calls,
  variable tempo targets round(sum(N/(speed*rate))). No per-block rounding.
  This also works when pitch and rate are changed together to keep their
  product constant. A setter without input does not relabel old input time.
  Output is capped to the earned target as input arrives.
- If the effective ratio changes, previously buffered post-stretch data is
  still handled using the ratio at its next processing call. Disabling the
  global duration cap in that case preserves the Q16.48 clock contract
  from 5c.1; the per-write sum is not generally the correct output count.
- For a variable segment with no unstretched input, drain only pending
  real FIR centers (using the exact Q16.48 count). When the cumulative
  duration target is known, trim only excess queued output. Do not feed
  artificial input to make up a deficit after the real input is empty.
  A shortfall is therefore possible and intentional until the upstream
  time-stretch duration drift is addressed.
- For variable segments with pending unstretched input, flush preserves
  the accumulated play time of that input while adding the existing zero
  lookahead. A later speed setter does not change the time of previously
  accepted input. For changing FIR ratio, use the rounded estimate of
  pending stretch-domain frames plus pending FIR frames and the real phase
  clock. The time-stretch estimate is not a sample-accurate automation
  schedule. The combined flush with pending stretch remains approximate
  when FIR ratio changes.
- For known duration targets with pending raw input, the existing DSP
  flush does its best to reach the earned count via its original
  zero-lookahead mechanism. It reports failure rather than inserting
  samples after DSP if that target cannot be reached. This does not imply
  an artifact-free endpoint: the stress test revealed zero-lookahead
  leakage into the emitted tail. No claim that all dynamic durations are
  exact or that transitions are click-free.

## New API

- sonicGetPendingInputFrames: real original-input frames still queued for
  time stretching. Frames, not scalar channel samples.
- sonicGetTimeStretchLookahead: nominal pitch analysis window in original
  input frames at the queued average stretch speed, or at the current
  setting if the queue is empty. Zero for unity bypass.
- sonicGetRemainingOutputFrames: count to read after a successful flush
  if no parameters or input change; includes ready output and unread
  previous-segment prefix. Returns -1 if a changing FIR ratio and pending
  time-stretch input make the count unpredictable, or on an invalid,
  failed, analysis-only or unrepresentably large stream. When a dynamic
  segment has no pending raw input, returns only actually scheduled output,
  bounded by the duration target if known. This is not a total delay figure.

Use these together with sonicSamplesAvailable, sonicGetResamplerLookahead
and sonicGetPendingResamplerFrames. The last two are in the post-stretch
input domain. End-to-end startup depends on the pitch-period decisions,
sample rate, ratios, current state, and client block size; the nominal
windows cannot simply be added.

## Validation

- 288 fixed-configuration block-by-block comparisons against 5c.1:
  bit-identical, including both native precisions, all three FIR modes,
  two reserve sizes and two block sizes. The existing comparison script's
  baseline label for the separate history/DC table is from 5b4; only the
  fixed-identity CSV is used from that script in this checkpoint.
- 972 variable-tempo synthetic tests against 5c.1 (486 per precision;
  all three modes, rate 1/1.25/2, randomly generated block/tempo profiles
  with fixed seed, interleaved reads, later speed setter before flush).
  954 exact (477 per precision), worst absolute difference 58 output
  frames compared with 1919 before. All forecasts matched actual successful
  flush counts. The remaining 18 have empty time-stretch input.
- 240 DC stress cases (120 per precision), wider tempo range 0.2..10:
  234 exact, max duration error 96 frames versus 6002 before.
  BUT 49 cases per precision have trailing near-zero samples (<1e-8)
  after the revised flush, max 329 frames, versus none in the baseline
  (which frequently cut thousands of expected output frames).
  Conventional synthetic lookahead is entering the tail. This is a
  known quality limitation, not a perfect fix; do not claim no padding
  artifacts while real stretch input remains.
- At 48 kHz, synthetic 200 Hz tone, one input frame per write:
  unity bypass 1 input frame; pure decimation r=2 Legacy 13,
  Hann 65, HQ 385 input frames. For speed 1.5, pitch 1, rate 2,
  Legacy and Hann first output at 1476 frames (30.75 ms), HQ 1956
  (40.75 ms). These are measured startup thresholds, not universal delay.
- C tests check all modes/precisions, compensated pitch+rate settings,
  unread prefixes, repeated flush, exact query, empty-tail deficit
  (110 frames in the deliberate case, no artificial output), final speed
  setter invariance and startup. GCC ASan/UBSan dynamic tests passed
  (leak detection disabled due to sandbox). Windows matrix includes suite.

## Next

5c.2b: improve true time-stretch duration drift during processing, correct
end handling without allowing synthetic lookahead to become emitted audio,
and implement/measure optional smooth automation. Do not fix duration with
arbitrary appended silence or reintroduce cut tails. Exact sample-timed
input automation and start/seek/gapless semantics need a separate contract.
5d: profile and optimize only after boundary behavior is understood.
