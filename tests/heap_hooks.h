/* Force-include this header ONLY when compiling the test copy of sonic.c.
   Include the actual platform allocator declarations before the aliases. */
#ifndef SONIC_TEST_HEAP_HOOKS_H
#define SONIC_TEST_HEAP_HOOKS_H
#include <stdlib.h>
#include "heap_tracker.h"
#define malloc sonicTrackMalloc
#define calloc sonicTrackCalloc
#define realloc sonicTrackRealloc
#define free sonicTrackFree
#endif
