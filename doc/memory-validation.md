# Automated memory validation

This is a test-only checkpoint following stage 5c.2a
(baebaec04f1759290548b945f272af6d917256bc). The DSP implementation and public
API are unchanged.

## Continuous validation

Every push to floating-point and every PR targeting that branch runs the
Linux sanitizers workflow first, then the four MSVC Windows configurations
(x86/x64, float32/64). The Windows jobs depend on the Linux sanitizer job.
The validation workflow can also be started manually. A failed check makes
the workflow fail; this does not change repository branch-protection rules.

Linux: AddressSanitizer and UndefinedBehaviorSanitizer, no recovery on
error, LeakSanitizer explicitly enabled (ASAN_OPTIONS=detect_leaks=1,
LSAN_OPTIONS=exitcode=23). Both native precisions; core, API/ABI,
allocation failures (heap/static), quality, resampler, variable controls,
duration, and instrumented lifetime tests. The test-only allocator tracker
is an additional, independent assertion of core allocation ownership.

Windows: ordinary MSVC regression suite, then a separately compiled test
copy of sonic.c with malloc/calloc/realloc/free intercepted by the tracker.
All ordinary float core, quality, Hann, HQ, dynamic-resampler and duration
suites are repeated under tracking, and the lifetime test is run. No
instrumentation is present in the normal library or audio processing.
The tracker requires exactly zero outstanding objects/bytes at process
exit and after stream destruction in the lifetime test. It rejects
untracked/double frees or reallocations, checks failed realloc preserves
ownership, and injects allocation failures in stream creation, format
reconfiguration and each allocation point in a successful DSP scenario
for all three resampler modes. It checks reset/recovery and destruction
after failures, and repeated simultaneous stream lifetimes.

A negative control deliberately leaves exactly 37 bytes allocated in a
test-only executable. It MUST print outstanding=1 leaked_bytes=37 and
exit with code 23. If it does not, the test job fails: a nonfunctioning
leak detector cannot silently pass. Normal tests must print
outstanding=0 leaked_bytes=0.

## Local execution and scope

Run make test-memory with the default heap-enabled core (both native
sample precisions). It does not need LeakSanitizer or external libraries.
The regular test-api target also exercises static-arena behavior.
The tracker accounts for allocations made directly by the main sonic.c
core via malloc, calloc, realloc and free; its test bookkeeping is
single-threaded and uses fixed static storage. It does not intercept the
whole process, arbitrary external dependencies, the optional spectrogram
implementation, OS handles or unexecuted paths. Linux LSan supplements
this by checking the nonsynthetic test processes. Neither tool proves
that every possible input and future application is leak-free; CPU time,
peak RSS, allocated capacity intentionally retained across reset, and
leaks are distinct concerns. The normal library has no tracking overhead.

The prior local sandbox cannot run LeakSanitizer reliably; use the CI
Linux job as the source for leak-sanitizer results. Local allocator
tracking remains useful independently of that limitation.
