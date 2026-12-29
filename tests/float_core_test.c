/* SonicFloat floating-point core regression tests.
   Licensed under the Apache 2.0 license. */
#include "sonic.h"
#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define RATE 44100
#define FRAMES 44100
#define CHANNELS 2
#define BLOCK 257

/* Exact passthrough includes values below a PCM16 LSB, above full scale,
   signed zero and, in double mode, differences smaller than a float32 ULP. */
static void testPassthrough(void) {
  float fin[] = {-2.25f, 1.75f, 1e-10f, -1e-10f, -0.0f, 0.123456789f};
  float fout[6];
  double din[] = {1.0 + 1e-12, -1.0 - 1e-12, 1e-20, -1e-20, -0.0, 0.0};
  double dout[6];
  sonicStream s = sonicCreateStream(RATE, 2);
#if SONIC_SAMPLE_BITS == 32
  int i;
#endif
  assert(s != NULL);
  assert(sonicWriteFloatToStream(s, fin, 3));
  assert(sonicReadFloatFromStream(s, fout, 1) == 1);
  assert(sonicReadFloatFromStream(s, fout + 2, 2) == 2);
  assert(memcmp(fin, fout, sizeof(fin)) == 0);
  assert(sonicFlushStream(s));
  assert(sonicSamplesAvailable(s) == 0);
  assert(sonicWriteDoubleToStream(s, din, 3));
  assert(sonicFlushStream(s));
  assert(sonicReadDoubleFromStream(s, dout, 3) == 3);
#if SONIC_SAMPLE_BITS == 64
  assert(memcmp(din, dout, sizeof(din)) == 0);
#else
  for (i = 0; i < 6; ++i) assert(dout[i] == (double)(float)din[i]);
#endif
  assert(sonicSamplesAvailable(s) == 0);
  sonicDestroyStream(s);
}

/* The old PCM entry points must remain exact at unity, including extrema. */
static void testPcm(void) {
  short sinput[65536], soutput[65536];
  unsigned char uinput[256], uoutput[256];
  double over[] = {-2, -1, 0, 1, 2};
  short clipped[5];
  int i;
  sonicStream s = sonicCreateStream(RATE, 1);
  assert(s != NULL);
  for (i = 0; i < 65536; ++i) sinput[i] = (short)(i - 32768);
  for (i = 0; i < 256; ++i) uinput[i] = (unsigned char)i;
  assert(sonicWriteShortToStream(s, sinput, 65536));
  assert(sonicReadShortFromStream(s, soutput, 65536) == 65536);
  assert(memcmp(sinput, soutput, sizeof(sinput)) == 0);
  assert(sonicWriteUnsignedCharToStream(s, uinput, 256));
  assert(sonicReadUnsignedCharFromStream(s, uoutput, 256) == 256);
  assert(memcmp(uinput, uoutput, sizeof(uinput)) == 0);
  assert(sonicWriteDoubleToStream(s, over, 5));
  assert(sonicReadShortFromStream(s, clipped, 5) == 5);
  assert(clipped[0] == -32768 && clipped[1] == -32768 && clipped[2] == 0 &&
         clipped[3] == 32767 && clipped[4] == 32767);
  sonicDestroyStream(s);
}

static void testVolume(void) {
  double in[] = {1.5, -1.5, 1e-12, -1e-12, 1.0 + 1e-12};
  double out[5];
  sonicStream s = sonicCreateStream(RATE, 1);
  assert(s != NULL);
  sonicSetVolume(s, 2.0f);
  assert(sonicWriteDoubleToStream(s, in, 5));
  assert(sonicReadDoubleFromStream(s, out, 5) == 5);
  assert(out[0] == 3.0 && out[1] == -3.0);
  assert(out[2] > 1.9e-12 && out[2] < 2.1e-12 && out[3] == -out[2]);
#if SONIC_SAMPLE_BITS == 64
  assert(out[4] == 2.0 * in[4]);
#else
  assert(out[4] == 2.0);
#endif
  sonicDestroyStream(s);
}

/* Stereo tracks retain independent amplitudes through tempo/pitch processing.
   Exercise two separate paths: tiny signal survives, full-scale overflow
   remains representable. Work in short, non-period-aligned blocks. */
static void testProcessing(int quality, float speed, float pitch, float rate,
                           int sampleRate, int channels) {
  double in[BLOCK * CHANNELS], out[BLOCK * CHANNELS];
  int i, j, frames, written = 0, read = 0, n;
  double peak1 = 0.0, peak2 = 0.0;
  double expected = FRAMES / ((double)speed * rate);
  sonicStream s = sonicCreateStream(sampleRate, channels);
  assert(s != NULL);
  sonicSetQuality(s, quality);
  sonicSetSpeed(s, speed);
  sonicSetPitch(s, pitch);
  sonicSetRate(s, rate);
  while (written < FRAMES) {
    frames = FRAMES - written < BLOCK ? FRAMES - written : BLOCK;
    for (i = 0; i < frames; ++i) {
      double wave = sin(6.283185307179586 * 220.0 * (written + i) / sampleRate);
      in[i * channels] = 2.0 * wave;
      if (channels == 2) in[i * channels + 1] = 1e-8 * wave;
    }
    assert(sonicWriteDoubleToStream(s, in, frames));
    written += frames;
    while ((n = sonicReadDoubleFromStream(s, out, BLOCK)) > 0) {
      for (j = 0; j < n; ++j) {
        double v = fabs(out[j * channels]);
        assert(v < 4.0);
        if (v > peak1) peak1 = v;
        if (channels == 2) {
          v = fabs(out[j * channels + 1]);
          assert(v < 2e-8);
          if (v > peak2) peak2 = v;
        }
      }
      read += n;
    }
  }
  assert(sonicFlushStream(s));
  while ((n = sonicReadDoubleFromStream(s, out, BLOCK)) > 0) read += n;
  /* Sonic's stretch operates in pitch periods, so permit a small duration
     error (roughly a few periods) rather than imposing a new algorithm. */
  if (fabs(read - expected) > sampleRate / 20.0) {
    fprintf(stderr, "Duration: q=%d speed=%g pitch=%g rate=%g expected=%g got=%d\n",
            quality, speed, pitch, rate, expected, read);
    abort();
  }
  assert(peak1 > 1.5);
  if (channels == 2) assert(peak2 > 5e-9);
  assert(sonicFlushStream(s));
  assert(sonicSamplesAvailable(s) == 0);
  sonicDestroyStream(s);
}

int main(void) {
  int q;
  testPassthrough();
  testPcm();
  testVolume();
  for (q = 0; q <= 1; ++q) {
    testProcessing(q, 0.7f, 1.0f, 1.0f, RATE, 2);
    testProcessing(q, 0.5f, 1.0f, 1.0f, RATE, 1);
    testProcessing(q, 1.5f, 1.0f, 1.0f, RATE, 2);
    testProcessing(q, 3.0f, 1.0f, 1.0f, 48000, 2);
    testProcessing(q, 1.0f, 1.0905077f, 1.0f, RATE, 2);
    testProcessing(q, 1.0f, 1.0f, 1.25f, RATE, 2);
  }
  printf("Floating-point core (%d-bit): all tests passed.\n", SONIC_SAMPLE_BITS);
  return 0;
}
