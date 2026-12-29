# Stage 5a: quality regression audit

This is an audit of **unchanged** DSP, not a resampler or time-stretch redesign.

## References and method

All three source trees came from the SonicFloat fork at immutable commits:
- Upstream Sonic (PCM16 internal): `b93885dcb70aae50c6f76b0fe4e0868f029a077e`.
- Stage 4a: `3641200ea9cae4ba5ec7832501761364c747f2fb`.
- Stage 4b: `3834308b12b5dc2a4fb221c758db3f0efe6de3c1`.

Five Linux shared libraries were built with GCC 14.2.0, `-O2 -std=c99 -fPIC -shared`, no fast-math. Stage 4a and 4b were built with both SONIC_SAMPLE_BITS settings, 32 and 64. Python uses NumPy 2.3.5 and SciPy 1.17.0. All cases use 44.1 kHz, streaming writes of 257 frames, full drainage and flush, and both quality settings. Synthetic signals are 3 seconds: silence, two single-tone tests (220/997 Hz), a tiny 220 Hz tone at -160 dBFS peak, a +6.02 dBFS tone, a three-tone signal, impulse, deterministic noise, stereo with silent right channel, and stereo with the right channel scaled by -2e-8. A separate generated English speech sample is about 11.8 seconds. Original Sonic is not given out-of-range float input because it converts to PCM16.

The optional Python diagnostics measure frame count, full-signal RMS and peak, finiteness, stereo leakage, impulse support, noise band energy, and sinusoidal fit residuals. The spectral analysis excludes up to 100 ms from each end, then uses a central window of at most 2 seconds. It reports both residual relative to fitted fundamental(s) and relative to nominal frequency, excluding DC. The fitted frequency is refined from the windowed FFT using continuous-frequency maximization; the known nominal frequency is used at unity. Harmonics 2–10 are projected from the residual as a diagnostic only. Residual includes time-stretch modulation, frequency drift, other spurs and noise; it is **not** a calibrated stationary THD+N or perceptual score. The -300 dB floor represents zero or below the reporting threshold. A separate bit-perfect unity test is already in the core regression suite.

## Findings

| Build | Cases | Non-finite results | Nonzero duration errors | Largest absolute duration error (frames) |
|---|---:|---:|---:|---:|
| Upstream | 424 | 0 | 385 | 384182 |
| 4a float32 | 472 | 0 | 413 | 392835 |
| 4a float64 | 472 | 0 | 413 | 392835 |
| 4b float32 | 472 | 0 | 0 | 0 |
| 4b float64 | 472 | 0 | 0 | 0 |

Total 2312 cases. Duration expectation: round(input frames / (speed * rate)), using the actual float control values. Results only establish this within the tested matrix; not a universal proof.

All five builds preserve digital silence. Upstream loses the -160 dBFS tone and the tiny stereo channel to PCM16 conversion; stage 4a and 4b preserve them. Stage 4b peak range for the tiny tone is about -160.0001 to -159.9923 dBFS, and the over-range tone remains around +6.0205 to +6.0283 dBFS. The silent right channel stays exactly zero.

At small speed changes from 0.95x to 1.05x, the residual of the fitted 220 Hz tone is around -48 dBc for quality 0 and -62 dBc for quality 1, nearly unchanged from stage 4a and upstream. For 997 Hz it is around -38 and -60 dBc, respectively. For the selected three-tone signal, both settings produce about -22.5 dBc. These are test-specific, not evidence that quality 1 always sounds better. A direct difference test on the speech sample across 16 settings per stage (native 32-bit vs native 64-bit, read via the double API before WAV conversion, identical output lengths) gave stage 4b residual RMS of -167.62 to -164.32 dBFS, peak difference no higher than -141.49 dBFS. This is a difference relative to digital full scale, not a subjective audibility conclusion.

### Phase-dependent transient loss: a stage 5b blocker

At pure rate=2 (speed=pitch=1), a 0.8-amplitude impulse in a 4096-frame buffer:
- Stage 4b: index 2048 or 2050 produces zero everywhere; index 2049 or 2051 produces a single sample with peak 0.8.
- Stage 4a: index 2048 produces peak approximately 0.1643; index 2049 produces peak approximately 0.7536, with six nonzero samples in both cases.
- Upstream exhibits approximately the same phase-dependent attenuation as stage 4a.

Both quality modes and native precisions reproduce the stage 4b result. This is explained by the exact fractional phase schedule introduced in 4b selecting integer grid phases and the unchanged unity-cutoff sinc kernel: at an integer rate the kernel's integer samples collapse to one nonzero tap, so some input positions are not sampled. The old inexact phase does not constitute a proper anti-alias filter.

A 16 kHz tone at 44.1 kHz and amplitude 0.5, processed with rate=2, aliases to 12.1 kHz with almost its original amplitude. Stage 4b steady-state RMS is -9.0309 dBFS; stage 4a is -9.0420 dBFS; upstream -9.0429 dBFS. This is a longstanding lack of rate-adaptive anti-alias suppression, exposed more clearly by exact phase scheduling. It is not a float32/64 arithmetic problem.

Do not reintroduce the old phase drift to make the impulse nonzero. Stage 5b should characterize passband and stopband and then evaluate a rate-adaptive low-pass kernel, preserving precise scheduling, output length and a documented low-latency option. Do not silently change the algorithm or claim alias-free operation.

## Reproduction (Linux)

Build from the three references, e.g. use separate Git worktrees. Example commands from the repository root:

```sh
git worktree add --detach /tmp/sonic-upstream b93885dcb70aae50c6f76b0fe4e0868f029a077e
git worktree add --detach /tmp/sonic-4a 3641200ea9cae4ba5ec7832501761364c747f2fb
git worktree add --detach /tmp/sonic-4b 3834308b12b5dc2a4fb221c758db3f0efe6de3c1
mkdir -p /tmp/sonic-audit/results /tmp/sonic-audit/listening
cc -O2 -std=c99 -fPIC -shared /tmp/sonic-upstream/sonic.c -lm -o /tmp/sonic-audit/upstream.so
for stage in 4a 4b; do
  for bits in 32 64; do
    cc -O2 -std=c99 -fPIC -shared -DSONIC_SAMPLE_BITS=$bits /tmp/sonic-$stage/sonic.c -lm -o /tmp/sonic-audit/stage${stage}_${bits}.so
  done
done
ffmpeg -v error -f lavfi -i "flite=voice=slt:text=The quick brown fox jumps over the lazy dog. Digital audio should preserve quiet details. This sentence contains voiced sounds and sharp consonants. We are testing small changes in playback speed." -ar 44100 -ac 1 -c:a pcm_f32le -y /tmp/sonic-audit/speech_source.wav
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for name in upstream stage4a_32 stage4a_64 stage4b_32 stage4b_64; do
  extra=""
  [ "$name" != upstream ] || extra="--upstream"
  python3 tests/float_quality_audit.py --lib /tmp/sonic-audit/$name.so --name "$name" --csv /tmp/sonic-audit/results/$name.csv --speech /tmp/sonic-audit/speech_source.wav --listening /tmp/sonic-audit/listening $extra
  python3 tests/float_quality_phase_probe.py --lib /tmp/sonic-audit/$name.so --name "$name" --csv /tmp/sonic-audit/results/phase_$name.csv $extra
done
for stage in stage4a stage4b; do
  python3 tests/float_quality_precision_null.py --lib32 /tmp/sonic-audit/${stage}_32.so --lib64 /tmp/sonic-audit/${stage}_64.so --stage "$stage" --speech /tmp/sonic-audit/speech_source.wav --csv /tmp/sonic-audit/results/precision_$stage.csv
done
make test-quality
```

The phase probe is diagnostic: deliberately does not assert preservation of the known failure. The separate portable C regression test asserts stable invariants at 44.1 and 48 kHz under active processing (180 cases per precision). It is included in Windows validation and has no Python dependency. Full measured CSVs and WAV audition files may be generated independently; WAV outputs are float32 files for compatibility even for the float64 processing build. Precision differences are measured directly before this conversion. Generated speech was tested, but no subjective listening claim, natural speech or music evaluation is made in 5a. The regular regression suite and API tests must remain passing.
