# Stage 6: time-stretch clock across changing tempo

Baseline: `cea6bb509182dfbb2c224b021b97f33718e6b321` (`floating-point`).

## Change

Keep a signed error in pre-resampling frames: actual newly generated frames
minus the requested duration of the consumed input. Calculate it before FIR
processing, using the existing buffered stretch speed. This also observes
fixed-parameter processing so a later transition can carry the real error.
Synthetic flush lookahead is not included. Reset and completed-flush paths
clear the clock.

For variable-parameter streams, initialize the original ordinary PICOLA
copy/overlap scheduler's `timeError` from this clock during processing (not
flush). This retains the existing pitch detector, overlap-add, two outer
regimes' fractional overlap rounding, unity copy path, and both Sonic quality
settings. The fixed-parameter sample path and FIR filters are unchanged. No
new public API or synthetic post-DSP samples are introduced.

The clock follows the existing averaged buffered-speed contract; it is not
sample-timed automation. Ordinary PICOLA can correct prior error when a
non-unity tempo gives it an opportunity. A direct transition to unity or an
empty real input queue may retain a shortfall; the outer regimes are not
changed to force an exact clock. Flush quality is a separate stage.

The new regression (`clock_carry`) reproduces a previous 58-frame shortfall
before flush at 48 kHz. It verifies the final duration and forecast for all
three FIR modes at rates 1, 1.25, 2 in both native precisions. The existing
empty-tail regression continues to forbid invented samples. The companion
stage-6 measurements exercise the same baseline against the updated code.
