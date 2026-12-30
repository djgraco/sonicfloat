/* SonicFloat test-only heap tracking (Apache-2.0). */
#ifndef SONIC_TEST_HEAP_TRACKER_H
#define SONIC_TEST_HEAP_TRACKER_H
#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif
void *sonicTrackMalloc(size_t bytes);
void *sonicTrackCalloc(size_t count, size_t size);
void *sonicTrackRealloc(void *old, size_t bytes);
void sonicTrackFree(void *p);
/* -1 disables injection; otherwise permit N allocation attempts and fail
   subsequent ones until disabled. Does not affect free. */
void sonicTrackFailAfter(int attempts);
size_t sonicTrackAttempts(void);
size_t sonicTrackInjectedFailures(void);
size_t sonicTrackLiveBlocks(void);
size_t sonicTrackLiveBytes(void);
void sonicTrackRequireEmpty(void);
#ifdef __cplusplus
}
#endif
#endif
