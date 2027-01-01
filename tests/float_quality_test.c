/* SonicFloat quality regression invariants, Apache-2.0.
   Spectral/residual measurements are separate diagnostics; this test asserts
   only properties that the floating-point stream is expected to preserve. */
#include "sonic.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#define BLOCK 257
#define CHANNELS 2
#define PI 3.14159265358979323846

typedef struct {
  float speed, pitch, rate;
} Controls;

static void fail(const char* reason, int sr, int q, Controls c, int mode) {
  fprintf(stderr, "%s: sr=%d q=%d speed=%g pitch=%g rate=%g signal=%d\n",
          reason, sr, q, c.speed, c.pitch, c.rate, mode);
  exit(1);
}

static void drain(sonicStream stream, int sr, int q, Controls c, int mode,
                  int* total, double* peakL, double* peakR) {
  sonicSample out[BLOCK * CHANNELS];
  int n, i;
  while ((n = sonicReadNativeFromStream(stream, out, BLOCK)) > 0) {
    for (i = 0; i < n; ++i) {
      double l = (double)out[i*CHANNELS], r = (double)out[i*CHANNELS+1];
      if (!(fabs(l) <= 8.0 && fabs(r) <= 8.0))
        fail("non-finite output or unreasonable peak", sr, q, c, mode);
      if (mode == 0 && (l != 0.0 || r != 0.0))
        fail("digital silence changed", sr, q, c, mode);
      if (mode == 1 && r != 0.0)
        fail("crosstalk into silent channel", sr, q, c, mode);
      if (fabs(l) > *peakL) *peakL = fabs(l);
      if (fabs(r) > *peakR) *peakR = fabs(r);
    }
    *total += n;
  }
}

static void run(int sr, int q, Controls c, int mode, int resampler) {
  sonicSample in[BLOCK * CHANNELS];
  sonicStream stream = sonicCreateStream(sr, CHANNELS);
  int i, pos, n, total = 0, expected, pending, forecast, beforeFlush;
  int frames = sr / 2;
  double peakL = 0.0, peakR = 0.0;
  if (!stream) fail("create", sr, q, c, mode);
  sonicSetSpeed(stream, c.speed);
  sonicSetPitch(stream, c.pitch);
  sonicSetRate(stream, c.rate);
  sonicSetQuality(stream, q);
  if (!sonicSetResamplerMode(stream, resampler)) fail("resampler selection", sr, q, c, mode);
  for (pos = 0; pos < frames; pos += n) {
    n = frames - pos < BLOCK ? frames - pos : BLOCK;
    for (i = 0; i < n; ++i) {
      double wave = sin(2.0 * PI * 220.0 * (pos+i) / sr);
      in[i*CHANNELS] = (sonicSample)(mode == 0 ? 0.0 : 2.0*wave);
      in[i*CHANNELS+1] = (sonicSample)(mode == 2 ? -1e-8*wave : 0.0);
    }
    if (!sonicWriteNativeToStream(stream, in, n))
      fail("write", sr, q, c, mode);
    drain(stream, sr, q, c, mode, &total, &peakL, &peakR);
  }
  pending = sonicGetPendingInputFrames(stream);
  forecast = sonicGetRemainingOutputFrames(stream);
  beforeFlush = total;
  if (forecast < 0 || !sonicFlushStream(stream)) fail("flush", sr, q, c, mode);
  drain(stream, sr, q, c, mode, &total, &peakL, &peakR);
  expected = (int)floor(frames / ((double)c.speed * (double)c.rate) + 0.5);
  /* A fully consumed stretch queue may not manufacture frames just to
     reach the nominal length. The forecast must still be exact. */
  if (total != beforeFlush + forecast || total > expected ||
      ((pending > 0 || fabs((double)c.speed / c.pitch - 1.0) < .00001) && total != expected))
    fail("incorrect duration", sr, q, c, mode);
  if (total < expected)
    printf("Empty-tail shortfall: sr=%d q=%d speed=%g pitch=%g rate=%g signal=%d resampler=%d frames=%d\n",
           sr,q,c.speed,c.pitch,c.rate,mode,resampler,expected-total);
  if (mode != 0 && peakL <= 1.0) fail("headroom lost", sr, q, c, mode);
  if (mode == 2 && !(peakR > 2e-9 && peakR < 3e-8))
    fail("sub-PCM16 signal lost or amplified", sr, q, c, mode);
  if (!sonicFlushStream(stream) || sonicSamplesAvailable(stream) != 0)
    fail("nonempty second flush", sr, q, c, mode);
  sonicDestroyStream(stream);
}

int main(void) {
  static const Controls cases[] = {
    {0.25f,1,1},{0.5f,1,1},{0.95f,1,1},{0.98f,1,1},
    {1,1,1},{1.01f,1,1},{1.02f,1,1},{1.05f,1,1},{2,1,1},{3,1,1},
    {1,0.917004f,1},{1,1.0905077f,1},{1,1,0.5f},{1,1,2},
    {0.8f,1.2f,1.1f}
  };
  int sr, q, mode, resampler, count = 0;
  size_t c;
  for (sr = 44100; sr <= 48000; sr += 3900)
    for (q = 0; q <= 1; ++q)
      for (c = 0; c < sizeof(cases)/sizeof(cases[0]); ++c)
        for (mode = 0; mode < 3; ++mode)
          for (resampler = SONIC_RESAMPLER_LEGACY; resampler <= SONIC_RESAMPLER_HQ; ++resampler) {
            run(sr,q,cases[c],mode,resampler);
            ++count;
          }
  printf("Quality invariants (%d-bit): %d cases passed.\n", SONIC_SAMPLE_BITS, count);
  return 0;
}
