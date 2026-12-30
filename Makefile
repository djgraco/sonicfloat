# This file was written by Bill Cox in 2010, and is licensed under the Apache
# 2.0 license.
#
# Note that -pthread is only included so that older Linux builds will be thread
# safe.  We call malloc, and older Linux versions only linked in the thread-safe
# malloc if -pthread is specified.

# Uncomment this if you want to link in spectrogram generation.  It is not
# needed to adjust speech speed or pitch.  It is included primarily to provide
# high-quality spectrograms with low CPU overhead, for applications such a
# speech recognition.
#USE_SPECTROGRAM=1

PREFIX=/usr

UNAME := $(shell uname)
ifeq ($(UNAME), Darwin)
  PREFIX=/usr/local
endif

BINDIR=$(PREFIX)/bin
LIBDIR=$(PREFIX)/lib
INCDIR=$(PREFIX)/include

SONAME=-soname,
SHARED_OPT=-shared
LIB_NAME=libsonic.so
LIB_INTERNAL_NAME=libsonic_internal.so
LIB_TAG=.0.3.0

ifeq ($(UNAME), Darwin)
  SONAME=-install_name,$(LIBDIR)/
  SHARED_OPT=-dynamiclib
  LIB_NAME=libsonic.dylib
  LIB_TAG=
endif

CFLAGS=-Wall -Wno-unused-function -g -ansi -fPIC -pthread
#CFLAGS ?= -O3
#CFLAGS += -Wall -Wno-unused-function -ansi -fPIC -pthread

CC ?= gcc

# Select the internal audio sample precision (32 or 64).
# Run make clean before changing this setting.
SAMPLE_BITS ?= 32
CPPFLAGS += -DSONIC_SAMPLE_BITS=$(SAMPLE_BITS)

# Set NO_MALLOC=1 as a parameter to make to compile Sonic with static buffers
# instead of calling malloc.  This is usefule primarily on microcontrollers.
ifeq ($(NO_MALLOC), 1)
  CFLAGS+= -DSONIC_NO_MALLOC
  # Set MAX_MEMORY=<memory size> if you need to incease the static memory buffer
  ifdef MAX_MEMORY
    CFLAGS+= -DSONIC_MAX_MEMORY=$(MAX_MEMORY)
  else
    # Scale the original 4096-byte PCM16 arena for the sample width.
    ifeq ($(SAMPLE_BITS), 64)
      CFLAGS+= -DSONIC_MAX_MEMORY=16384
    else
      CFLAGS+= -DSONIC_MAX_MEMORY=8192
    endif
  endif
endif

ifdef MIN_PITCH
  CFLAGS+= -DSONIC_MIN_PITCH=$(MIN_PITCH)
endif

EXTRA_SRC=
# Set this to empty if not using spectrograms.
FFTLIB=
ifeq ($(USE_SPECTROGRAM), 1)
  CFLAGS+= -DSONIC_SPECTROGRAM
  EXTRA_SRC+= spectrogram.c
  FFTLIB= -L$(LIBDIR) -lfftw3
endif
EXTRA_OBJ=$(EXTRA_SRC:.c=.o)

all: sonic sonic_lite sonic_experimental $(LIB_NAME)$(LIB_TAG) libsonic.a libsonic_internal.a $(LIB_INTERNAL_NAME)$(LIB_TAG)

sonic: main.o libsonic.a
	$(CC) $(CFLAGS) $(LDFLAGS) -o sonic main.o libsonic.a -lm $(FFTLIB)

sonic_lite: wave.c wave.h main_lite.c sonic_lite.c sonic_lite.h
	$(CC) $(CFLAGS) $(LDFLAGS) -o sonic_lite sonic_lite.c wave.c main_lite.c

sonic_experimental: wave.c wave.h main_experimental.c sonic_experimental.c sonic_experimental.h
	$(CC) $(CFLAGS) $(LDFLAGS) -o sonic_experimental sonic_experimental.c wave.c main_experimental.c -lm

sonic.o: sonic.c sonic.h
	$(CC) $(CPPFLAGS) $(CFLAGS) -c sonic.c

# Define a version of sonic with the internal names defined so others (i.e. Speedy)
# can build new APIs that superscede the default API.
sonic_internal.o: sonic.c sonic.h
	$(CC) $(CPPFLAGS) $(CFLAGS) -DSONIC_INTERNAL -c sonic.c -o sonic_internal.o

wave.o: wave.c wave.h
	$(CC) $(CPPFLAGS) $(CFLAGS) -c wave.c

main.o: main.c sonic.h wave.h
	$(CC) $(CPPFLAGS) $(CFLAGS) -c main.c

spectrogram.o: spectrogram.c sonic.h
	$(CC) $(CPPFLAGS) $(CFLAGS) -DSONIC_SPECTROGRAM -c spectrogram.c

$(LIB_NAME)$(LIB_TAG): $(EXTRA_OBJ) sonic.o wave.o
	$(CC) $(CFLAGS) $(LDFLAGS) $(SHARED_OPT) -Wl,$(SONAME)$(LIB_NAME) $(EXTRA_OBJ) sonic.o -o $(LIB_NAME)$(LIB_TAG) $(FFTLIB) wave.o
ifneq ($(UNAME), Darwin)
	ln -sf $(LIB_NAME)$(LIB_TAG) $(LIB_NAME)
	ln -sf $(LIB_NAME)$(LIB_TAG) $(LIB_NAME).0
endif

$(LIB_INTERNAL_NAME)$(LIB_TAG): $(EXTRA_OBJ) sonic_internal.o wave.o  # No spectrogram needed here.
	$(CC) $(CFLAGS) $(LDFLAGS) $(SHARED_OPT) -Wl,$(SONAME)$(LIB_INTERNAL_NAME) $(EXTRA_OBJ) sonic_internal.o -o $(LIB_INTERNAL_NAME)$(LIB_TAG) $(FFTLIB)  wave.o
ifneq ($(UNAME), Darwin)
	ln -sf $(LIB_INTERNAL_NAME)$(LIB_TAG) $(LIB_INTERNAL_NAME)
	ln -sf $(LIB_INTERNAL_NAME)$(LIB_TAG) $(LIB_INTERNAL_NAME).0
endif

libsonic.a: $(EXTRA_OBJ) sonic.o wave.o
	$(AR) cqs libsonic.a $(EXTRA_OBJ) sonic.o wave.o

# Define a version of sonic with the internal names defined so others (i.e. Speedy)
# can build new APIs that superscede the default API.
libsonic_internal.a: $(EXTRA_OBJ) sonic_internal.o wave.o
	$(AR) cqs libsonic_internal.a $(EXTRA_OBJ) sonic_internal.o wave.o

install: sonic $(LIB_NAME)$(LIB_TAG) sonic.h
	install -d $(DESTDIR)$(BINDIR) $(DESTDIR)$(INCDIR) $(DESTDIR)$(LIBDIR)
	install sonic $(DESTDIR)$(BINDIR)
	install sonic.h $(DESTDIR)$(INCDIR)
	install libsonic.a $(DESTDIR)$(LIBDIR)
	install $(LIB_NAME)$(LIB_TAG) $(DESTDIR)$(LIBDIR)
ifneq ($(UNAME), Darwin)
	ln -sf $(LIB_NAME)$(LIB_TAG) $(DESTDIR)$(LIBDIR)/$(LIB_NAME)
	ln -sf $(LIB_NAME)$(LIB_TAG) $(DESTDIR)$(LIBDIR)/$(LIB_NAME).0
endif

uninstall:
	rm -f $(DESTDIR)$(BINDIR)/sonic
	rm -f $(DESTDIR)$(INCDIR)/sonic.h
	rm -f $(DESTDIR)$(LIBDIR)/libsonic.a
	rm -f $(DESTDIR)$(LIBDIR)/$(LIB_NAME)$(LIB_TAG)
	rm -f $(DESTDIR)$(LIBDIR)/$(LIB_NAME).0
	rm -f $(DESTDIR)$(LIBDIR)/$(LIB_NAME)

clean:
	rm -f *.o sonic sonic_lite sonic_experimental $(LIB_NAME)* libsonic.a libsonic_internal.a test.wav sonic_unit_test sonic_float_test32 sonic_float_test64 sonic_float_quality_test32 sonic_float_quality_test64 sonic_float_api_test* sonic_float_alloc_test* sonic_resampler_hann_test32 sonic_resampler_hann_test64 sonic_resampler_hq_test32 sonic_resampler_hq_test64 sonic_resampler_dynamic_test32 sonic_resampler_dynamic_test64 sonic_duration_dynamic_test32 sonic_duration_dynamic_test64 sonic_heap_*.o sonic_heap_*.test sonic_heap_*-negative.log

check:
	./sonic -s 2.0 ./samples/talking.wav ./test.wav

test: sonic_unit_test
	./sonic_unit_test

sonic_unit_test: tests/runtests.c tests/sonic_api_test.c tests/input_clamping_test.c tests/genwave.c sonic.c sonic.h tests/tests.h tests/genwave.h
	$(CC) $(CPPFLAGS) $(CFLAGS) -I. -o sonic_unit_test tests/runtests.c tests/sonic_api_test.c tests/input_clamping_test.c tests/genwave.c sonic.c -lm

# Compile the same regression suite with both native sample precisions.
.PHONY: test-float
test-float:
	$(CC) $(filter-out -DSONIC_SAMPLE_BITS=%,$(CPPFLAGS)) $(CFLAGS) -DSONIC_SAMPLE_BITS=32 -I. -o sonic_float_test32 tests/float_core_test.c sonic.c -lm $(EXTRA_SRC) $(FFTLIB)
	./sonic_float_test32
	$(CC) $(filter-out -DSONIC_SAMPLE_BITS=%,$(CPPFLAGS)) $(CFLAGS) -DSONIC_SAMPLE_BITS=64 -I. -o sonic_float_test64 tests/float_core_test.c sonic.c -lm $(EXTRA_SRC) $(FFTLIB)
	./sonic_float_test64

# Stable signal invariants, separate from the diagnostic spectral audit.
.PHONY: test-quality
test-quality:
	$(CC) $(filter-out -DSONIC_SAMPLE_BITS=%,$(CPPFLAGS)) $(CFLAGS) -DSONIC_SAMPLE_BITS=32 -I. -o sonic_float_quality_test32 tests/float_quality_test.c sonic.c -lm $(EXTRA_SRC) $(FFTLIB)
	./sonic_float_quality_test32
	$(CC) $(filter-out -DSONIC_SAMPLE_BITS=%,$(CPPFLAGS)) $(CFLAGS) -DSONIC_SAMPLE_BITS=64 -I. -o sonic_float_quality_test64 tests/float_quality_test.c sonic.c -lm $(EXTRA_SRC) $(FFTLIB)
	./sonic_float_quality_test64

# Centered adaptive Hann and HQ FIR regression with independent direct evaluation.
.PHONY: test-resampler
test-resampler:
	$(CC) $(filter-out -DSONIC_SAMPLE_BITS=%,$(CPPFLAGS)) $(CFLAGS) -DSONIC_SAMPLE_BITS=32 -I. -o sonic_resampler_hann_test32 tests/resampler_hann_test.c sonic.c -lm $(EXTRA_SRC) $(FFTLIB)
	./sonic_resampler_hann_test32
	$(CC) $(filter-out -DSONIC_SAMPLE_BITS=%,$(CPPFLAGS)) $(CFLAGS) -DSONIC_SAMPLE_BITS=64 -I. -o sonic_resampler_hann_test64 tests/resampler_hann_test.c sonic.c -lm $(EXTRA_SRC) $(FFTLIB)
	./sonic_resampler_hann_test64
	$(CC) $(filter-out -DSONIC_SAMPLE_BITS=%,$(CPPFLAGS)) $(CFLAGS) -DSONIC_SAMPLE_BITS=32 -I. -o sonic_resampler_hq_test32 tests/resampler_hq_test.c sonic.c -lm $(EXTRA_SRC) $(FFTLIB)
	./sonic_resampler_hq_test32
	$(CC) $(filter-out -DSONIC_SAMPLE_BITS=%,$(CPPFLAGS)) $(CFLAGS) -DSONIC_SAMPLE_BITS=64 -I. -o sonic_resampler_hq_test64 tests/resampler_hq_test.c sonic.c -lm $(EXTRA_SRC) $(FFTLIB)
	./sonic_resampler_hq_test64

# Variable-ratio clock, FIR history and end-of-stream contract.
.PHONY: test-dynamic
test-dynamic:
	$(CC) $(filter-out -DSONIC_SAMPLE_BITS=%,$(CPPFLAGS)) $(CFLAGS) -DSONIC_SAMPLE_BITS=32 -I. -o sonic_resampler_dynamic_test32 tests/resampler_dynamic_test.c sonic.c -lm $(EXTRA_SRC) $(FFTLIB)
	./sonic_resampler_dynamic_test32
	$(CC) $(filter-out -DSONIC_SAMPLE_BITS=%,$(CPPFLAGS)) $(CFLAGS) -DSONIC_SAMPLE_BITS=64 -I. -o sonic_resampler_dynamic_test64 tests/resampler_dynamic_test.c sonic.c -lm $(EXTRA_SRC) $(FFTLIB)
	./sonic_resampler_dynamic_test64

# Variable tempo accounting, flush boundaries and timing queries.
.PHONY: test-duration
test-duration:
	$(CC) $(filter-out -DSONIC_SAMPLE_BITS=%,$(CPPFLAGS)) $(CFLAGS) -DSONIC_SAMPLE_BITS=32 -I. -o sonic_duration_dynamic_test32 tests/duration_dynamic_test.c sonic.c -lm $(EXTRA_SRC) $(FFTLIB)
	./sonic_duration_dynamic_test32
	$(CC) $(filter-out -DSONIC_SAMPLE_BITS=%,$(CPPFLAGS)) $(CFLAGS) -DSONIC_SAMPLE_BITS=64 -I. -o sonic_duration_dynamic_test64 tests/duration_dynamic_test.c sonic.c -lm $(EXTRA_SRC) $(FFTLIB)
	./sonic_duration_dynamic_test64

# C++ clients, the SONIC_INTERNAL shim, and failure-atomic reconfiguration.
# The static-arena test uses a bounded memory budget to force allocation failure.
.PHONY: test-api
test-api:
	set -e; for bits in 32 64; do \
	  $(CC) $(filter-out -DSONIC_SAMPLE_BITS=%,$(CPPFLAGS)) $(CFLAGS) -DSONIC_SAMPLE_BITS=$$bits -c sonic.c -o sonic_float_api_$$bits.o; \
	  $(CXX) $(CXXFLAGS) -std=c++11 -DSONIC_SAMPLE_BITS=$$bits -I. tests/float_api_cpp_test.cpp sonic_float_api_$$bits.o -lm -o sonic_float_api_test$$bits; \
	  ./sonic_float_api_test$$bits; \
	  $(CC) $(filter-out -DSONIC_SAMPLE_BITS=%,$(CPPFLAGS)) $(CFLAGS) -DSONIC_SAMPLE_BITS=$$bits -DSONIC_INTERNAL -c sonic.c -o sonic_float_api_internal_$$bits.o; \
	  $(CXX) $(CXXFLAGS) -std=c++11 -DSONIC_SAMPLE_BITS=$$bits -DSONIC_INTERNAL -I. tests/float_api_cpp_test.cpp sonic_float_api_internal_$$bits.o -lm -o sonic_float_api_test_internal$$bits; \
	  ./sonic_float_api_test_internal$$bits; \
	  $(CC) $(filter-out -DSONIC_SAMPLE_BITS=%,$(CPPFLAGS)) $(CFLAGS) -DSONIC_SAMPLE_BITS=$$bits -Dcalloc=sonicTestCalloc -c sonic.c -o sonic_float_alloc_$$bits.o; \
	  $(CC) $(CFLAGS) -DSONIC_SAMPLE_BITS=$$bits -I. tests/float_alloc_test.c sonic_float_alloc_$$bits.o -lm -o sonic_float_alloc_test$$bits; \
	  ./sonic_float_alloc_test$$bits; \
	  $(CC) $(filter-out -DSONIC_SAMPLE_BITS=%,$(CPPFLAGS)) $(CFLAGS) -DSONIC_SAMPLE_BITS=$$bits -DSONIC_NO_MALLOC -DSONIC_MAX_MEMORY=131072 -I. tests/float_alloc_test.c sonic.c -lm -o sonic_float_alloc_test_static$$bits; \
	  ./sonic_float_alloc_test_static$$bits; \
	done
	$(CXX) $(CXXFLAGS) -std=c++11 -DSONIC_SAMPLE_BITS=32 -DEXPECT_SAMPLE_BITS=64 -I. tests/float_api_cpp_test.cpp sonic_float_api_64.o -lm -o sonic_float_api_test_mixed
	./sonic_float_api_test_mixed

# Test-only heap wrappers and a negative control that MUST fail (exit 23).
# The wrappers are not linked into the production library. Run with the
# default heap-enabled core; the bounded static arena has separate tests.
.PHONY: test-memory
test-memory:
	set -e; for bits in 32 64; do \
	  $(CC) $(filter-out -DSONIC_SAMPLE_BITS=% -DSONIC_NO_MALLOC -DSONIC_MAX_MEMORY=%,$(CPPFLAGS)) $(filter-out -ansi -DSONIC_NO_MALLOC -DSONIC_MAX_MEMORY=%,$(CFLAGS)) -std=c99 -DSONIC_SAMPLE_BITS=$$bits -include tests/heap_hooks.h -c sonic.c -o sonic_heap_$$bits.o; \
	  $(CC) $(filter-out -ansi,$(CFLAGS)) -std=c99 -c tests/heap_tracker.c -o sonic_heap_tracker_$$bits.o; \
	  for suite in float_core_test float_quality_test resampler_hann_test resampler_hq_test resampler_dynamic_test duration_dynamic_test heap_lifecycle_test; do \
	    printf '\nTracked float%s: %s\n' $$bits $$suite; \
	    $(CC) $(filter-out -ansi -DSONIC_NO_MALLOC -DSONIC_MAX_MEMORY=%,$(CFLAGS)) -std=c99 -DSONIC_SAMPLE_BITS=$$bits -I. tests/$$suite.c sonic_heap_$$bits.o sonic_heap_tracker_$$bits.o -lm -o sonic_heap_$$bits-$$suite.test; \
	    ./sonic_heap_$$bits-$$suite.test; \
	  done; \
	  rc=0; ./sonic_heap_$$bits-heap_lifecycle_test.test --intentional-leak > sonic_heap_$$bits-negative.log 2>&1 || rc=$$?; \
	  test "$$rc" = 23; grep 'outstanding=1 leaked_bytes=37' sonic_heap_$$bits-negative.log; \
	done

coverage:
	$(CC) $(CPPFLAGS) $(CFLAGS) -I. -fprofile-arcs -ftest-coverage -o sonic_coverage tests/runtests.c tests/sonic_api_test.c tests/input_clamping_test.c tests/genwave.c sonic.c -lm
	./sonic_coverage
	gcov -o sonic_coverage-sonic.gcno sonic.c

fuzz:
	clang $(CPPFLAGS) -fsanitize=fuzzer -g -O1 -I. tests/fuzz_main.c sonic.c -o fuzz_sonic


libspeedy.so:
	cd speedy; make libspeedy.so  SONIC_DIR=.. FFTW_DIR=../../fftw

speedy_wave: libsonic_internal.so
	cd speedy; make speedy_wave SONIC_DIR=.. FFTW_DIR=../../fftw
	# You will probably also need to set the LDPATH.  For example
	#    export LD_LIBRARY_PATH=/usr/local/lib:../kissfft:speedy:.

