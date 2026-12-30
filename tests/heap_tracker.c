/* SonicFloat test-only heap tracking (Apache-2.0).
   No heap allocations in the bookkeeping. These tests run single-threaded.
   Do not link this file into production audio processing. */
#include "heap_tracker.h"
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <limits.h>

#define TRACK_CAPACITY 4096
typedef struct { void *p; size_t bytes; } HeapEntry;
static HeapEntry live[TRACK_CAPACITY];
static size_t allocs, reallocs, frees, attempts, injected;
static size_t blocks, bytesLive, peakBlocks, peakBytes;
static int registered, failAfter = -1;

static void trackerError(const char *msg) {
  fprintf(stderr, "HEAP TRACKER ERROR: %s\n", msg);
  fflush(stderr);
  /* _Exit also works from an atexit callback, without recursive callbacks. */
  _Exit(23);
}

static void requireEmpty(int report) {
  size_t i, n = 0, bytes = 0;
  for (i = 0; i < TRACK_CAPACITY; ++i) {
    if (live[i].p != NULL) {
      ++n;
      bytes += live[i].bytes;
    }
  }
  if (n != blocks || bytes != bytesLive) trackerError("inconsistent allocation ledger");
  if (report || n != 0) {
    fprintf(n ? stderr : stdout,
            "Tracked heap: alloc=%zu realloc=%zu free=%zu injected=%zu "
            "peak_blocks=%zu peak_bytes=%zu outstanding=%zu leaked_bytes=%zu\n",
            allocs, reallocs, frees, injected, peakBlocks, peakBytes, n, bytes);
    fflush(n ? stderr : stdout);
  }
  if (n != 0) trackerError("outstanding allocations");
}

static void checkExit(void) { requireEmpty(1); }

static void initialize(void) {
  if (!registered) {
    if (atexit(checkExit) != 0) trackerError("atexit registration failed");
    registered = 1;
  }
}

static size_t find(void *p) {
  size_t i;
  for (i = 0; i < TRACK_CAPACITY; ++i) if (live[i].p == p) return i;
  trackerError(p ? "unknown pointer or double free/realloc" : "tracking table exhausted");
  return 0;
}

static void add(void *p, size_t bytes) {
  size_t i;
  if (p == NULL) return;
  if (bytes > SIZE_MAX - bytesLive) trackerError("tracked byte count overflow");
  i = find(NULL);
  live[i].p = p;
  live[i].bytes = bytes;
  ++blocks;
  bytesLive += bytes;
  if (blocks > peakBlocks) peakBlocks = blocks;
  if (bytesLive > peakBytes) peakBytes = bytesLive;
}

static int shouldFail(void) {
  initialize();
  ++attempts;
  if (failAfter == 0) {
    ++injected;
    return 1;
  }
  if (failAfter > 0) --failAfter;
  return 0;
}

void *sonicTrackMalloc(size_t bytes) {
  void *p;
  if (shouldFail()) return NULL;
  p = malloc(bytes);
  if (p != NULL) { ++allocs; add(p, bytes); }
  return p;
}

void *sonicTrackCalloc(size_t count, size_t size) {
  void *p;
  if (shouldFail()) return NULL;
  if (size != 0 && count > SIZE_MAX / size) return NULL;
  p = calloc(count, size);
  if (p != NULL) { ++allocs; add(p, count * size); }
  return p;
}

void *sonicTrackRealloc(void *old, size_t bytes) {
  size_t i = 0;
  int hadOld = old != NULL;
  void *p;
  /* Sonic's resizing contract always requests a positive capacity. Do
     not silently assume one platform's realloc(p, 0) semantics. */
  if (bytes == 0) trackerError("zero-size realloc");
  if (hadOld) i = find(old);
  if (shouldFail()) return NULL;
  p = realloc(old, bytes);
  if (p == NULL) return NULL; /* The old block is still owned and tracked. */
  ++reallocs;
  if (hadOld) {
    bytesLive -= live[i].bytes;
    if (bytes > SIZE_MAX - bytesLive) trackerError("tracked byte count overflow");
    live[i].p = p;
    live[i].bytes = bytes;
    bytesLive += bytes;
    if (bytesLive > peakBytes) peakBytes = bytesLive;
  } else add(p, bytes);
  return p;
}

void sonicTrackFree(void *p) {
  if (p != NULL) {
    size_t i = find(p);
    bytesLive -= live[i].bytes;
    live[i].p = NULL;
    live[i].bytes = 0;
    --blocks;
    ++frees;
  }
  free(p);
}

void sonicTrackFailAfter(int n) { failAfter = n; }
size_t sonicTrackAttempts(void) { return attempts; }
size_t sonicTrackInjectedFailures(void) { return injected; }
size_t sonicTrackLiveBlocks(void) { return blocks; }
size_t sonicTrackLiveBytes(void) { return bytesLive; }
void sonicTrackRequireEmpty(void) { requireEmpty(0); }
