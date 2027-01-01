/* SonicFloat test-only heap lifetime and allocation-failure coverage.
   Apache-2.0. Link only with the instrumented core and tracker. */
#include "sonic.h"
#include "heap_tracker.h"
#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define FRAMES 4096
static sonicSample signal[2 * FRAMES];

static void trackerSelfTest(void) {
  void *p = sonicTrackMalloc(37);
  void *q = sonicTrackCalloc(3, 17);
  void *resized;
  assert(p != NULL && q != NULL);
  assert(sonicTrackLiveBlocks() == 2 && sonicTrackLiveBytes() == 88);
  sonicTrackFailAfter(0);
  assert(sonicTrackRealloc(p, 93) == NULL);
  assert(sonicTrackLiveBlocks() == 2 && sonicTrackLiveBytes() == 88);
  sonicTrackFailAfter(-1);
  resized = sonicTrackRealloc(p, 93);
  assert(resized != NULL);
  assert(sonicTrackLiveBlocks() == 2 && sonicTrackLiveBytes() == 144);
  sonicTrackFree(resized);
  sonicTrackFree(q);
  sonicTrackFree(NULL);
  sonicTrackRequireEmpty();
}

static void failedCreationAndFormat(void) {
  sonicStream s;
  sonicSample out[4];
  int i;
  for (i = 0; i < 5; ++i) {
    sonicTrackFailAfter(i);
    assert(sonicCreateStream(8000, 1) == NULL);
    sonicTrackFailAfter(-1);
    sonicTrackRequireEmpty();
  }
  for (i = 0; i < 4; ++i) {
    size_t n, bytes;
    s = sonicCreateStream(8000, 1);
    assert(s && sonicWriteNativeToStream(s, signal, 4));
    n = sonicTrackLiveBlocks();
    bytes = sonicTrackLiveBytes();
    sonicTrackFailAfter(i);
    assert(!sonicSetStreamFormat(s, 48000, 2));
    sonicTrackFailAfter(-1);
    assert(sonicTrackLiveBlocks() == n && sonicTrackLiveBytes() == bytes);
    assert(sonicGetSampleRate(s) == 8000 && sonicGetNumChannels(s) == 1);
    assert(sonicReadNativeFromStream(s, out, 4) == 4);
    assert(memcmp(out, signal, sizeof out) == 0);
    sonicDestroyStream(s);
    sonicTrackRequireEmpty();
  }
}

static sonicStream newStream(int mode) {
  sonicStream s = sonicCreateStream(8000, 2);
  assert(s != NULL);
  assert(sonicSetResamplerMode(s, mode));
  assert(sonicSetResamplerHistoryFrames(s, 2048));
  sonicSetSpeed(s, .71f);
  sonicSetPitch(s, 1.25f);
  sonicSetRate(s, .5f);
  return s;
}

static int process(sonicStream s) {
  if (!sonicWriteNativeToStream(s, signal, FRAMES)) return 0;
  sonicSetSpeed(s, 1.6f);
  sonicSetRate(s, 1.25f);
  if (!sonicWriteNativeToStream(s, signal, FRAMES / 2)) return 0;
  return sonicFlushStream(s);
}

/* Enumerate every allocation attempt along a successful DSP scenario, then
   force each one to fail in isolation on a fresh stream. The failed buffer
   may be still owned, and a partial DSP failure may require reset. Both
   cases must be safely destructible and must recover after reset. */
static void failEveryDspAllocation(int mode) {
  sonicStream s;
  size_t first, count, i;
  int recover;
  s = newStream(mode);
  first = sonicTrackAttempts();
  assert(process(s));
  count = sonicTrackAttempts() - first;
  assert(count > 0 && count < 1024);
  sonicDestroyStream(s);
  sonicTrackRequireEmpty();
  for (i = 0; i < count; ++i) {
    size_t failures;
    sonicSample out[4];
    s = newStream(mode);
    failures = sonicTrackInjectedFailures();
    sonicTrackFailAfter((int)i);
    (void)process(s);
    sonicTrackFailAfter(-1);
    assert(sonicTrackInjectedFailures() > failures);
    /* Cover destruction after a failed DSP call, both directly and after
       explicit recovery. A reset is allowed to retain capacity. */
    recover = (i % 2 == 0);
    if (recover) {
      sonicResetStream(s);
      sonicSetSpeed(s, 1);
      sonicSetPitch(s, 1);
      sonicSetRate(s, 1);
      assert(sonicWriteNativeToStream(s, signal, 2));
      assert(sonicFlushStream(s));
      assert(sonicReadNativeFromStream(s, out, 2) == 2);
      assert(memcmp(out, signal, sizeof out) == 0);
    }
    sonicDestroyStream(s);
    sonicTrackRequireEmpty();
  }
  printf("mode=%d: %zu DSP allocation failure points checked\n", mode, count);
}

/* A terminal-only expansion must leave previously finalized output intact
   on allocation failure, and reset must permit normal reuse. */
static void failFlushAllocation(int mode) {
  sonicStream s=sonicCreateStream(8000,2);
  sonicSample out[4];
  int prefix=2;
  assert(s && sonicSetResamplerMode(s,mode));
  assert(sonicWriteNativeToStream(s,signal,prefix));
  assert(sonicFlushStream(s) && sonicSamplesAvailable(s)==prefix);
  sonicSetSpeed(s,.05f);
  assert(sonicWriteNativeToStream(s,signal,200));
  assert(sonicGetPendingInputFrames(s)==200 && sonicSamplesAvailable(s)==prefix);
  sonicTrackFailAfter(0);
  assert(!sonicFlushStream(s));
  sonicTrackFailAfter(-1);
  assert(sonicReadNativeFromStream(s,out,prefix)==prefix);
  assert(memcmp(out,signal,sizeof out)==0);
  sonicResetStream(s); sonicSetSpeed(s,1);
  assert(sonicWriteNativeToStream(s,signal,prefix) && sonicFlushStream(s));
  assert(sonicReadNativeFromStream(s,out,prefix)==prefix);
  assert(memcmp(out,signal,sizeof out)==0);
  sonicDestroyStream(s); sonicTrackRequireEmpty();
}

static void repeatedLifetimes(void) {
  int i;
  for (i = 0; i < 20; ++i) {
    sonicStream a = newStream(i % 3);
    sonicStream b = newStream((i + 1) % 3);
    assert(process(a) && process(b));
    assert(sonicSetStreamFormat(a, 48000, 1));
    sonicResetStream(b);
    sonicDestroyStream(a);
    assert(sonicTrackLiveBlocks() > 0); /* b must still own its buffers. */
    assert(sonicSetStreamFormat(b, 16000, 2));
    sonicDestroyStream(b);
    sonicTrackRequireEmpty();
  }
}

int main(int argc, char **argv) {
  int i;
  if (argc == 2 && strcmp(argv[1], "--intentional-leak") == 0) {
    /* Negative control: the atexit hook must exit nonzero, not merely log. */
    volatile void *leaked = sonicTrackMalloc(37);
    if (leaked == NULL) return 2;
    return 0;
  }
  for (i = 0; i < 2 * FRAMES; ++i)
    signal[i] = (sonicSample)(.5 * sin(i * .037) + .1 * cos(i * .17));
  trackerSelfTest();
  failedCreationAndFormat();
  for (i = 0; i < 3; ++i) { failEveryDspAllocation(i); failFlushAllocation(i); }
  repeatedLifetimes();
  sonicDestroyStream(NULL);
  sonicTrackRequireEmpty();
  printf("Heap lifecycle (%d-bit): all tests passed.\n", SONIC_SAMPLE_BITS);
  return 0;
}
