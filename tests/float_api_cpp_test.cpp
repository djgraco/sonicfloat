/* SonicFloat C++ API and linkage smoke test (Apache 2.0 license). */
#include "sonic.h"
#include <cassert>
#include <cstring>
#include <cstdio>
#include <type_traits>

#ifndef EXPECT_SAMPLE_BITS
#define EXPECT_SAMPLE_BITS SONIC_SAMPLE_BITS
#endif

int main() {
#if SONIC_SAMPLE_BITS == 32
  static_assert(std::is_same<sonicSample, float>::value, "native type");
#else
  static_assert(std::is_same<sonicSample, double>::value, "native type");
#endif
  assert(sonicGetSampleBits() == EXPECT_SAMPLE_BITS);
  sonicStream s = sonicCreateStream(48000, 2);
  assert(s);
  const sonicSample in[] = {static_cast<sonicSample>(2.0), static_cast<sonicSample>(-0.5),
                            static_cast<sonicSample>(1e-12), static_cast<sonicSample>(-0.125)};
  sonicSample out[4];
  assert(sonicWriteNativeToStream(s, in, 2));
  assert(sonicReadNativeFromStream(s, out, 2) == 2);
  assert(std::memcmp(in, out, sizeof in) == 0);

  /* Explicit double I/O must work even when the client's header was compiled
     for a different native sample type than the linked library. */
  const double precise[] = {1.0 + 1e-12, -1.0 - 1e-12};
  double result[2];
  assert(sonicWriteDoubleToStream(s, precise, 1));
  assert(sonicReadDoubleFromStream(s, result, 1) == 1);
  for (int i = 0; i < 2; ++i) {
    double expected = EXPECT_SAMPLE_BITS == 64 ? precise[i] :
                                               static_cast<double>(static_cast<float>(precise[i]));
    assert(result[i] == expected);
  }
  assert(sonicSetStreamFormat(s, 44100, 1));
  sonicResetStream(s);
  assert(sonicGetResamplerMode(s) == SONIC_RESAMPLER_LEGACY);
  assert(sonicSetResamplerMode(s, SONIC_RESAMPLER_HANN));
  assert(sonicGetResamplerMode(s) == SONIC_RESAMPLER_HANN);
  sonicResetStream(s);
  assert(sonicGetResamplerMode(s) == SONIC_RESAMPLER_HANN);
  assert(sonicSetResamplerMode(s, SONIC_RESAMPLER_HQ));
  assert(sonicGetResamplerMode(s) == SONIC_RESAMPLER_HQ);
  sonicResetStream(s);
  assert(sonicGetResamplerMode(s) == SONIC_RESAMPLER_HQ);
  assert(sonicSetResamplerHistoryFrames(s, 768));
  assert(sonicGetResamplerHistoryFrames(s) == 768);
  assert(sonicGetResamplerSmoothingFrames(s) == 0);
  assert(sonicSetResamplerSmoothingFrames(s, 240));
  sonicResetStream(s);
  assert(sonicGetResamplerSmoothingFrames(s) == 240);
  assert(sonicGetResamplerLookahead(s) == 0);
  assert(sonicGetPendingResamplerFrames(s) == 0);
  assert(sonicGetPendingInputFrames(s) == 0);
  assert(sonicGetTimeStretchLookahead(s) == 0);
  assert(sonicGetRemainingOutputFrames(s) == 0);
  assert(sonicGetChordPitch(s) == 0); /* deprecated API still links */
  sonicDestroyStream(s);
  std::printf("C++ API: client=%d library=%d passed.\n", SONIC_SAMPLE_BITS,
              EXPECT_SAMPLE_BITS);
}
