/* SonicFloat buffer reconfiguration failure tests (Apache 2.0 license).
   Heap mode links sonic.c built with -Dcalloc=sonicTestCalloc.
   Static mode uses a deliberately limited single-stream arena. */
#include "sonic.h"
#include <assert.h>
#include <stdlib.h>
#include <stdio.h>
#include <string.h>

#ifndef SONIC_NO_MALLOC
static int failAfter = -1;

void* sonicTestCalloc(size_t num, size_t size) {
  if (failAfter == 0) return NULL;
  if (failAfter > 0) --failAfter;
  return calloc(num, size);
}
#endif

int main(void) {
  sonicSample in[] = {1.75, -0.5, 1e-10, -1.75};
  sonicSample out[4];
  sonicStream s;
  int i, token = 42;

#ifndef SONIC_NO_MALLOC
  /* Exercise every allocation failure during stream creation. */
  for (i = 0; i < 5; ++i) {
    failAfter = i;
    assert(sonicCreateStream(8000, 1) == NULL);
  }
  failAfter = -1;
#endif
  s = sonicCreateStream(8000, 1);
  assert(s != NULL);
  sonicSetUserData(s, &token);
  for (i = 0; i < 4; ++i) {
    assert(sonicWriteNativeToStream(s, in, 4));
#ifndef SONIC_NO_MALLOC
    /* Fail each of the four replacement allocations independently. */
    failAfter = i;
    assert(!sonicSetStreamFormat(s, 44100, 2));
    failAfter = -1;
#else
    /* This format cannot fit into the test arena. The preflight must not
       touch the existing stream or its queued samples. */
    assert(!sonicSetStreamFormat(s, 500000, 32));
#endif
    assert(sonicGetSampleRate(s) == 8000);
    assert(sonicGetNumChannels(s) == 1);
    assert(sonicGetUserData(s) == &token);
    assert(sonicSamplesAvailable(s) == 4);
    assert(sonicReadNativeFromStream(s, out, 4) == 4);
    assert(memcmp(in, out, sizeof in) == 0);
  }
  /* Repeated successful reconfigurations must not accumulate allocations in
     the single-stream static arena. */
  for (i = 0; i < 100; ++i) {
    assert(sonicWriteNativeToStream(s, in, 4));
    assert(sonicSetStreamFormat(s, 16000, 2));
    assert(sonicSamplesAvailable(s) == 0);
    assert(sonicSetStreamFormat(s, 8000, 1));
    assert(sonicGetUserData(s) == &token);
  }
  sonicDestroyStream(s);
  sonicDestroyStream(NULL);
#ifdef SONIC_NO_MALLOC
  /* Force a real partial DSP allocation failure in the limited static arena.
     Zero overlaps are now supported, so the old artificial failure case is
     no longer an error. Previously queued output must remain intact. */
  {
    sonicSample input[128] = {0};
    s = sonicCreateStream(1000, 1);
    assert(s != NULL);
    input[0] = 2.0;
    assert(sonicWriteNativeToStream(s, input, 1));
    sonicSetSpeed(s, 0.05f);
    sonicSetPitch(s, 20.0f);
    assert(!sonicWriteNativeToStream(s, input, 128));
    assert(sonicSamplesAvailable(s) == 1);
    assert(!sonicFlushStream(s));
    sonicSetSpeed(s, 1.0f);
    sonicSetPitch(s, 1.0f);
    assert(!sonicWriteNativeToStream(s, input, 1));
    assert(sonicReadNativeFromStream(s, out, 1) == 1 && out[0] == 2.0);
    sonicResetStream(s);
    assert(sonicWriteNativeToStream(s, input, 3));
    assert(sonicFlushStream(s));
    assert(sonicReadNativeFromStream(s, out, 3) == 3);
    assert(memcmp(out, input, 3 * sizeof(*input)) == 0);
    sonicDestroyStream(s);
  }
  puts("Static arena format changes and allocation failure passed.");
#else
  puts("Heap allocation failure and format changes passed.");
#endif
  return 0;
}
