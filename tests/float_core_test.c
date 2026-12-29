/* SonicFloat floating-point core regression tests.
   Licensed under the Apache 2.0 license. */
#include "sonic.h"
#include <assert.h>
#include <limits.h>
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

/* Resampling reference derived from the upstream 12-tap Hann-windowed sinc
   formula. The table is calculated independently at runtime for this test,
   rather than reading the library's table. The output frame index and requested
   rate give a direct reference for phase scheduling across writes and reads. */
#define REF_TAPS 12
#define REF_GRID 50
#define REF_TABLE_SIZE (REF_TAPS * REF_GRID + 1)
#define REF_FRAMES 13037
#define REF_PI 3.14159265358979323846

static void makeReferenceSinc(double* table) {
  int k;
  for (k = 0; k < REF_TABLE_SIZE; ++k) {
    double x = (double)k / REF_GRID;
    double y = REF_PI * (x - REF_TAPS / 2.0);
    double hann = 0.5 * (1.0 - cos(2.0 * REF_PI * x / REF_TAPS));
    table[k] = hann * (y == 0.0 ? 1.0 : sin(y) / y);
  }
}

static double referenceSincSample(const double* table, const double* input,
                                  int inputFrames, int channels, int channel,
                                  int outputFrame, double rate) {
  /* Independent direct evaluation of output time, not the decoder's
     fixed-point phase accumulator. These rates are exactly representable. */
  double phase = outputFrame * rate;
  size_t position = (size_t)floor(phase);
  double fraction = 1.0 - (phase - position);
  double gridPhase = fraction * REF_GRID;
  int index = (int)gridPhase;
  double remainder = gridPhase - index;
  double sum = 0.0;
  int tap;
  for (tap = 0; tap < REF_TAPS; ++tap) {
    int left = tap * REF_GRID + index;
    double coefficient = table[left];
    if (remainder != 0.0) coefficient = table[left] * (1.0 - remainder) + table[left + 1] * remainder;
    if (position + tap < (size_t)inputFrames) {
      sum += input[(position + tap) * channels + channel] * coefficient;
    }
  }
  return (double)(sonicSample)sum;
}

static void checkResampledBlock(const double* table, const double* input,
                                int channels, const double* output, int frames,
                                int offset, double rate,
                                double* maxError) {
  int i, ch;
#if SONIC_SAMPLE_BITS == 32
  const double tolerance = 4e-7;
#else
  const double tolerance = 2e-13;
#endif
  for (i = 0; i < frames; ++i) {
    for (ch = 0; ch < channels; ++ch) {
      double expected = referenceSincSample(table, input, REF_FRAMES, channels,
                                            ch, offset + i, rate);
      double actual = output[i * channels + ch];
      /* The second channel is 1e-9 of nominal amplitude, below a PCM16 LSB.
         Check the error relative to that scale too, rather than allowing a
         small signal to disappear within a full-scale absolute tolerance. */
      double scale = ch == 0 ? 1.0 : 1e-9;
      double error = fabs(actual - expected) / scale;
      if (!(error <= tolerance)) {
        fprintf(stderr, "Sinc reference mismatch at frame %d, channel %d: "
                        "expected %.17g, got %.17g (scaled error %.9g)\n",
                offset + i, ch, expected, actual, error);
        abort();
      }
      if (error > *maxError) *maxError = error;
    }
  }
}

static double testSincReference(int sampleRate, float rate, int channels) {
  double table[REF_TABLE_SIZE];
  double out[BLOCK * CHANNELS];
  double* input = (double*)malloc((size_t)REF_FRAMES * channels * sizeof(double));
  double maxError = 0.0;
  int i, written = 0, read = 0, n, frames, expectedBeforeFlush;
  sonicStream s = sonicCreateStream(sampleRate, channels);
  assert(s != NULL && input != NULL);
  makeReferenceSinc(table);
  for (i = 0; i < REF_FRAMES; ++i) {
    double wave = 1.8 * sin(2.0 * REF_PI * 220.0 * i / sampleRate) +
                  0.6 * cos(2.0 * REF_PI * 0.37 * i);
    /* Include an impulse and values above full scale. Represent each input
       exactly as the selected internal sample type would store it. */
    if (i == REF_FRAMES / 2) wave += 2.0;
    input[i * channels] = (double)(sonicSample)wave;
    if (channels == 2) input[i * channels + 1] = (double)(sonicSample)(wave * -1e-9);
  }
  sonicSetRate(s, rate);
  while (written < REF_FRAMES) {
    frames = REF_FRAMES - written < BLOCK ? REF_FRAMES - written : BLOCK;
    assert(sonicWriteDoubleToStream(s, input + written * channels, frames));
    written += frames;
    while ((n = sonicReadDoubleFromStream(s, out, BLOCK)) > 0) {
      checkResampledBlock(table, input, channels, out, n, read,
                          rate, &maxError);
      read += n;
    }
    /* The original FIR has a 12-frame lookahead. Check the exact number of
       output frames producible from the available input before flushing. */
    expectedBeforeFlush = written > REF_TAPS ?
        (int)ceil((written - REF_TAPS) / (double)rate) : 0;
    assert(read == expectedBeforeFlush);
  }
  assert(sonicFlushStream(s));
  while ((n = sonicReadDoubleFromStream(s, out, BLOCK)) > 0) {
    checkResampledBlock(table, input, channels, out, n, read,
                        rate, &maxError);
    read += n;
  }
  /* Fixed controls round the complete real input duration once. */
  assert(read == (int)floor(REF_FRAMES / (double)rate + 0.5));
  assert(sonicFlushStream(s));
  assert(sonicSamplesAvailable(s) == 0);
  sonicDestroyStream(s);
  free(input);
  return maxError;
}

static void testSincResampler(void) {
  static const struct { int rate; float ratio; int channels; } cases[] = {
    {44100, 0.5f, 2}, {44100, 2.0f, 2}, {44100, 0.83f, 2},
    {44100, 1.25f, 2}, {44100, 1.0905077f, 2}, {44100, 0.9170040f, 2},
    {48000, 1.001f, 2}, {96000, 1.5f, 2}, {8000, 0.7f, 1},
    {1000, 0.05f, 1}, {1000, 20.0f, 1}
  };
  size_t i;
  double maxError = 0.0;
  for (i = 0; i < sizeof(cases) / sizeof(cases[0]); ++i) {
    double error = testSincReference(cases[i].rate, cases[i].ratio, cases[i].channels);
    if (error > maxError) maxError = error;
  }
  printf("Sinc reference (%d-bit): %lu cases, max scaled error %.9g.\n",
         SONIC_SAMPLE_BITS, (unsigned long)(sizeof(cases) / sizeof(cases[0])), maxError);
}

/* The native aliases are compile-time conveniences, while the precision
   query reports the actual linked implementation. Invalid buffer/count
   combinations must leave a previously queued output block intact. */
static void testNativeApi(void) {
  sonicSample in[] = { (sonicSample)1.75, (sonicSample)-1e-12,
                       (sonicSample)(1.0 + 1e-12), (sonicSample)-0.0 };
  sonicSample out[4];
  sonicStream s = sonicCreateStream(44100, 2);
  assert(s != NULL);
  assert(sonicGetSampleBits() == SONIC_SAMPLE_BITS);
  assert(sizeof(sonicSample) * 8 == SONIC_SAMPLE_BITS);
  assert(sonicWriteNativeToStream(s, in, 2));
  assert(sonicWriteNativeToStream(s, NULL, 0));
  assert(!sonicWriteNativeToStream(s, NULL, 1));
  assert(!sonicWriteNativeToStream(s, in, -1));
  assert(!sonicWriteShortToStream(s, NULL, 1));
  assert(!sonicWriteUnsignedCharToStream(s, NULL, -1));
  assert(sonicReadNativeFromStream(s, NULL, 2) == 0);
  assert(sonicReadNativeFromStream(s, out, -1) == 0);
  assert(sonicSamplesAvailable(s) == 2);
  assert(sonicReadNativeFromStream(s, out, 2) == 2);
  assert(memcmp(in, out, sizeof(in)) == 0);
  sonicDestroyStream(s);
}

/* Read a complete processed stream. The caller provides enough capacity. */
static int renderDouble(sonicStream s, const double* in, int frames,
                        double* out, int capacity) {
  int available;
  assert(sonicWriteDoubleToStream(s, in, frames));
  assert(sonicFlushStream(s));
  available = sonicSamplesAvailable(s);
  assert(available <= capacity);
  assert(sonicReadDoubleFromStream(s, out, capacity) == available);
  return available;
}

static void testResetAndStreamFormat(void) {
  enum { N = 3000, CAPACITY = N * 4 };
  double* in = (double*)malloc(N * 2 * sizeof(double));
  double* out = (double*)malloc(CAPACITY * 2 * sizeof(double));
  double* expected = (double*)malloc(CAPACITY * 2 * sizeof(double));
  int i, got, ref;
  int token = 7;
  sonicStream s = sonicCreateStream(44100, 2);
  sonicStream fresh;
  assert(s && in && out && expected);
  for (i = 0; i < N * 2; ++i) in[i] = 1.1 * sin(0.03 * i) + 1e-12;
  sonicSetSpeed(s, 1.3f);
  sonicSetPitch(s, 1.0905077f);
  sonicSetRate(s, 0.9f);
  sonicSetVolume(s, 1.2f);
  sonicSetQuality(s, 1);
  sonicSetUserData(s, &token);
  assert(sonicWriteDoubleToStream(s, in, N));
  assert(sonicSamplesAvailable(s) > 0);
  /* Reset both pending output and partially processed pitch/tempo state. */
  sonicResetStream(s);
  assert(sonicSamplesAvailable(s) == 0);
  assert(sonicGetSampleRate(s) == 44100 && sonicGetNumChannels(s) == 2);
  assert(sonicGetSpeed(s) == 1.3f && sonicGetPitch(s) == 1.0905077f);
  assert(sonicGetRate(s) == 0.9f && sonicGetVolume(s) == 1.2f);
  assert(sonicGetQuality(s) == 1 && sonicGetUserData(s) == &token);
  fresh = sonicCreateStream(44100, 2);
  assert(fresh);
  sonicSetSpeed(fresh, 1.3f);
  sonicSetPitch(fresh, 1.0905077f);
  sonicSetRate(fresh, 0.9f);
  sonicSetVolume(fresh, 1.2f);
  sonicSetQuality(fresh, 1);
  got = renderDouble(s, in, N, out, CAPACITY);
  ref = renderDouble(fresh, in, N, expected, CAPACITY);
  assert(got > 0 && got == ref);
  assert(memcmp(out, expected, (size_t)got * 2 * sizeof(double)) == 0);
  sonicDestroyStream(fresh);

  /* The legacy setters are expected to discard queued frames too. */
  sonicSetSpeed(s, 1.0f);
  sonicSetPitch(s, 1.0f);
  sonicSetRate(s, 1.0f);
  sonicSetVolume(s, 1.0f);
  assert(sonicWriteDoubleToStream(s, in, N));
  sonicSetSampleRate(s, 48000);
  assert(sonicGetSampleRate(s) == 48000 && sonicSamplesAvailable(s) == 0);
  assert(sonicWriteDoubleToStream(s, in, N));
  sonicSetNumChannels(s, 1);
  assert(sonicGetNumChannels(s) == 1 && sonicSamplesAvailable(s) == 0);
  assert(sonicWriteDoubleToStream(s, in, N));
  assert(sonicSetStreamFormat(s, 96000, 2));
  assert(sonicGetSampleRate(s) == 96000 && sonicGetNumChannels(s) == 2);
  assert(sonicSamplesAvailable(s) == 0 && sonicGetUserData(s) == &token);
  assert(sonicWriteDoubleToStream(s, in, N));
  assert(sonicSetStreamFormat(s, 96000, 2)); /* same format also resets */
  assert(sonicSamplesAvailable(s) == 0);
  assert(sonicWriteDoubleToStream(s, in, N));
  assert(sonicReadDoubleFromStream(s, out, CAPACITY) == N);
  for (i = 0; i < N * 2; ++i) assert(out[i] == (double)(sonicSample)in[i]);
  sonicDestroyStream(s);
  free(in);
  free(out);
  free(expected);
}

static void testOneShotApi(void) {
  enum { N = 2000, CAPACITY = N * 3 };
  double* in = (double*)malloc(N * 2 * sizeof(double));
  double* buf = (double*)malloc(CAPACITY * 2 * sizeof(double));
  double* ref = (double*)malloc(CAPACITY * 2 * sizeof(double));
  float oldFloat[] = { -0.75f, 0.123456789f, 1e-10f, 1.75f };
  float oldFloatExpected[4];
  short oldShort[] = { -32768, 0, 32767, 1 };
  short oldShortExpected[4];
  int i, got, expected;
  sonicStream s;
  assert(in && buf && ref);
  for (i = 0; i < N * 2; ++i) in[i] = 1.7 * sin(i * 0.011) + 1e-12;
  memcpy(buf, in, N * 2 * sizeof(double));
  /* Deliberately too little output capacity; no caller sample may change. */
  assert(sonicChangeDoubleSpeed(buf, N, N, 0.5f, 1, 1, 1, 0, 44100, 2) == 0);
  assert(memcmp(buf, in, N * 2 * sizeof(double)) == 0);
  assert(sonicChangeDoubleSpeed(buf, N, N - 1, 1, 1, 1, 1, 0, 44100, 2) == 0);
  assert(memcmp(buf, in, N * 2 * sizeof(double)) == 0);

  s = sonicCreateStream(44100, 2);
  assert(s);
  sonicSetSpeed(s, 0.5f);
  expected = renderDouble(s, in, N, ref, CAPACITY);
  sonicDestroyStream(s);
  got = sonicChangeDoubleSpeed(buf, N, CAPACITY, 0.5f, 1, 1, 1, 0, 44100, 2);
  assert(got > N && got == expected);
  assert(memcmp(buf, ref, (size_t)got * 2 * sizeof(double)) == 0);

  memcpy(oldFloatExpected, oldFloat, sizeof(oldFloat));
  memcpy(oldShortExpected, oldShort, sizeof(oldShort));
  assert(sonicChangeFloatSpeed(oldFloat, 4, 1, 1, 1, 1, 0, 44100, 1) == 4);
  assert(sonicChangeShortSpeed(oldShort, 4, 1, 1, 1, 1, 0, 44100, 1) == 4);
  assert(memcmp(oldFloat, oldFloatExpected, sizeof(oldFloat)) == 0);
  assert(memcmp(oldShort, oldShortExpected, sizeof(oldShort)) == 0);
  free(in);
  free(buf);
  free(ref);
}

/* Oversized interleaved counts must fail before reading even one sample. */
static void testFrameBoundsAndControls(void) {
  sonicStream s = sonicCreateStream(8000, 32);
  float fin[32] = {0};
  double din[32] = {0};
  short sinput[32] = {0};
  unsigned char uinput[32] = {0};
  sonicSample out[32];
  volatile double minusOne = -1.0;
  float notANumber = (float)sqrt(minusOne);
  assert(s != NULL);
  assert(sonicWriteFloatToStream(s, fin, 1));
  assert(!sonicWriteFloatToStream(s, fin, INT_MAX));
  assert(!sonicWriteDoubleToStream(s, din, INT_MAX));
  assert(!sonicWriteShortToStream(s, sinput, INT_MAX));
  assert(!sonicWriteUnsignedCharToStream(s, uinput, INT_MAX));
  assert(sonicSamplesAvailable(s) == 1);
  assert(sonicReadNativeFromStream(s, out, 1) == 1);
  sonicSetSpeed(s, 0.8f);
  sonicSetPitch(s, 1.2f);
  sonicSetRate(s, 1.1f);
  sonicSetVolume(s, 2.0f);
  sonicSetSpeed(s, notANumber);
  sonicSetPitch(s, notANumber);
  sonicSetRate(s, notANumber);
  sonicSetVolume(s, notANumber);
  assert(sonicGetSpeed(s) == 0.8f);
  assert(sonicGetPitch(s) == 1.2f);
  assert(sonicGetRate(s) == 1.1f);
  assert(sonicGetVolume(s) == 2.0f);
  assert(!sonicFlushStream(NULL));
  sonicDestroyStream(s);
}

/* Exact duration for fixed controls, including previously unrepresentable
   sub-frame overlaps. Cover very short clips, fragmented writes and reads,
   and the independent effect of pitch on duration. */
static void testFixedDuration(void) {
  static const struct { int sr, frames; float speed, pitch, rate; } cases[] = {
    {1000, 120, 20.0f, 0.05f, 1.0f}, {1000, 120, 0.05f, 20.0f, 1.0f},
    {1000, 120, 1.0f, 0.05f, 0.05f}, {1000, 120, 1.0f, 20.0f, 20.0f},
    {8000, 960, 0.05f, 1.0f, 0.05f}, {8000, 960, 20.0f, 0.05f, 1.0f},
    {16000, 6400, 0.05f, 1.0f, 1.0f}, {16000, 6400, 20.0f, 1.0f, 1.0f},
    {44100, 1, 2.0f, 1.0f, 0.7f}, {44100, 2, 1.0f, 1.3f, 1.6f},
    {44100, 7, 0.8f, 1.2f, 1.1f}, {44100, 1024, 1.001f, 1.0f, 1.0f},
    {48000, 3211, 0.8f, 1.3f, 1.1f}
  };
  sonicSample in[BLOCK], out[1024];
  size_t c;
  int q, i, pos, n, total, block, expected;
  sonicStream s;
  for (c = 0; c < sizeof(cases) / sizeof(cases[0]); ++c) {
    for (q = 0; q <= 1; ++q) {
      s = sonicCreateStream(cases[c].sr, 1);
      assert(s != NULL);
      sonicSetQuality(s, q);
      sonicSetSpeed(s, cases[c].speed);
      sonicSetPitch(s, cases[c].pitch);
      sonicSetRate(s, cases[c].rate);
      expected = (int)floor(cases[c].frames / ((double)cases[c].speed * cases[c].rate) + 0.5);
      pos = total = 0;
      while (pos < cases[c].frames) {
        block = cases[c].frames - pos;
        if (block > BLOCK) block = BLOCK;
        for (i = 0; i < block; ++i) in[i] = (sonicSample)(0.7 * sin((pos + i) * 0.17));
        assert(sonicWriteNativeToStream(s, in, block));
        pos += block;
        while ((n = sonicReadNativeFromStream(s, out, 1024)) > 0) {
          total += n;
          assert(total <= expected);
          for (i = 0; i < n; ++i) assert(out[i] == out[i] && fabs(out[i]) < 4.0);
        }
      }
      assert(sonicFlushStream(s));
      assert(sonicFlushStream(s));
      while ((n = sonicReadNativeFromStream(s, out, 1024)) > 0) {
        total += n;
        for (i = 0; i < n; ++i) assert(out[i] == out[i] && fabs(out[i]) < 4.0);
      }
      if (total != expected) fprintf(stderr, "Duration case %lu q=%d: %d != %d\n", (unsigned long)c, q, total, expected);
      assert(total == expected);
      sonicDestroyStream(s);
    }
  }
}

/* A finalized segment can remain unread while the next segment starts.
   These old frames must not be counted against the new duration budget. */
static void testFinalizedPrefix(void) {
  sonicSample in[12], out[12];
  sonicStream s = sonicCreateStream(RATE, 1);
  int i;
  assert(s != NULL);
  for (i = 0; i < 12; ++i) in[i] = (sonicSample)(i + 1);
  assert(sonicWriteNativeToStream(s, in, 12));
  assert(sonicFlushStream(s));
  sonicSetRate(s, 2.0f);
  assert(sonicWriteNativeToStream(s, in, 12));
  assert(sonicSamplesAvailable(s) == 12);
  assert(sonicReadNativeFromStream(s, out, 6) == 6);
  assert(memcmp(out, in, 6 * sizeof(*in)) == 0);
  assert(sonicFlushStream(s));
  assert(sonicSamplesAvailable(s) == 12);
  assert(sonicReadNativeFromStream(s, out, 6) == 6);
  assert(memcmp(out, in + 6, 6 * sizeof(*in)) == 0);
  assert(sonicReadNativeFromStream(s, out, 6) == 6);
  assert(sonicSamplesAvailable(s) == 0);
  sonicDestroyStream(s);
}

/* Changing pitch also changes the effective resampling ratio. Exercise
   in-flight changes, including unity, and drain every queued output block. */
static void testRateTransitions(void) {
  static const float pitches[] = {0.6f, 1.5f, 1.0f, 0.9f, 2.0f, 0.5f, 1.0f};
  sonicSample in[BLOCK], out[BLOCK];
  sonicStream s = sonicCreateStream(RATE, 1);
  int i, j, k, n, total = 0;
  double expected = 0;
  assert(s != NULL);
  for (i = 0; i < BLOCK; ++i) in[i] = 1.75;
  for (k = 0; k < 8; ++k) {
    for (j = 0; j < (int)(sizeof pitches / sizeof pitches[0]); ++j) {
      sonicSetPitch(s, pitches[j]);
      sonicSetSpeed(s, pitches[j]);
      assert(sonicWriteNativeToStream(s, in, BLOCK));
      expected += BLOCK / (double)pitches[j];
      while ((n = sonicReadNativeFromStream(s, out, BLOCK)) > 0) {
        total += n;
        for (i = 0; i < n; ++i) assert(out[i] == out[i] && fabs(out[i]) < 4.0);
      }
    }
  }
  assert(sonicFlushStream(s));
  while ((n = sonicReadNativeFromStream(s, out, BLOCK)) > 0) total += n;
  /* Phase restarts at changes; this is a stability/bounded-length test,
     not a claim of gapless parameter automation or exact dynamic duration. */
  assert(fabs(total - expected) < expected * 0.05);
  assert(sonicFlushStream(s) && sonicSamplesAvailable(s) == 0);
  sonicDestroyStream(s);
}

/* Repeatedly setting the same rate should not reset its fractional phase. */
static void testRepeatedRateSetter(void) {
  sonicSample in[BLOCK], a[BLOCK * 10], b[BLOCK * 10];
  sonicStream s = sonicCreateStream(RATE, 1);
  sonicStream t = sonicCreateStream(RATE, 1);
  int i, j, n;
  assert(s && t);
  sonicSetRate(s, 1.23f);
  sonicSetRate(t, 1.23f);
  for (i = 0; i < 8; ++i) {
    for (j = 0; j < BLOCK; ++j) in[j] = (sonicSample)sin((i * BLOCK + j) * 0.1);
    sonicSetRate(t, 1.23f);
    assert(sonicWriteNativeToStream(s, in, BLOCK));
    assert(sonicWriteNativeToStream(t, in, BLOCK));
  }
  assert(sonicFlushStream(s) && sonicFlushStream(t));
  n = sonicSamplesAvailable(s);
  assert(n == sonicSamplesAvailable(t) && n > 0 && n < BLOCK * 10);
  assert(sonicReadNativeFromStream(s, a, n) == n);
  assert(sonicReadNativeFromStream(t, b, n) == n);
  assert(memcmp(a, b, (size_t)n * sizeof *a) == 0);
  sonicDestroyStream(s);
  sonicDestroyStream(t);
}

int main(void) {
  int q;
  testFrameBoundsAndControls();
  testFixedDuration();
  testFinalizedPrefix();
  testRateTransitions();
  testRepeatedRateSetter();
  testPassthrough();
  testPcm();
  testVolume();
  testSincResampler();
  testNativeApi();
  testResetAndStreamFormat();
  testOneShotApi();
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
