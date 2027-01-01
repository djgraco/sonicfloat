#ifndef SONIC_H_
#define SONIC_H_

/* Sonic library
   Copyright 2010
   Bill Cox
   This file is part of the Sonic Library.

   This file is licensed under the Apache 2.0 license.
   Modified for SonicFloat: selectable floating-point sample processing.
*/

/*
The Sonic Library implements a new algorithm invented by Bill Cox for the
specific purpose of speeding up speech by high factors at high quality.  It
generates smooth speech at speed up factors as high as 6X, possibly more.  It is
also capable of slowing down speech, and generates high quality results
regardless of the speed up or slow down factor.  For speeding up speech by 2X or
more, the following equation is used:

    newSamples = period/(speed - 1.0)
    scale = 1.0/newSamples;

where period is the current pitch period, determined using AMDF or any other
pitch estimator, and speed is the speedup factor.  If the current position in
the input stream is pointed to by "samples", and the current output stream
position is pointed to by "out", then newSamples number of samples can be
generated with:

    out[t] = (samples[t]*(newSamples - t) + samples[t + period]*t)/newSamples;

where t = 0 to newSamples - 1.

For speed factors < 2X, the PICOLA algorithm is used.  The above
algorithm is first used to double the speed of one pitch period.  Then, enough
input is directly copied from the input to the output to achieve the desired
speed up factor, where 1.0 < speed < 2.0.  The amount of data copied is derived:

    speed = (2*period + length)/(period + length)
    speed*length + speed*period = 2*period + length
    length(speed - 1) = 2*period - speed*period
    length = period*(2 - speed)/(speed - 1)

For slowing down speech where 0.5 < speed < 1.0, a pitch period is inserted into
the output twice, and length of input is copied from the input to the output
until the output desired speed is reached.  The length of data copied is:

    length = period*(speed - 0.5)/(1 - speed)

For slow down factors below 0.5, no data is copied, and an algorithm
similar to high speed factors is used.
*/

/* Uncomment this to use sin-wav based overlap add which in theory can improve
   sound quality slightly, at the expense of lots of floating point math. */
/* #define SONIC_USE_SIN */

/* Build-time internal sample precision; define consistently when compiling
   the library sources. The public float/double stream signatures do not
   depend on this setting. */
#ifndef SONIC_SAMPLE_BITS
#define SONIC_SAMPLE_BITS 32
#endif
#if SONIC_SAMPLE_BITS == 32
typedef float sonicSample;
#elif SONIC_SAMPLE_BITS == 64
typedef double sonicSample;
#else
#error SONIC_SAMPLE_BITS must be 32 or 64
#endif

#ifdef __cplusplus
extern "C" {
#endif

#ifdef SONIC_INTERNAL
/* The following #define's are used to change the names of the routines defined
 * here so that a new library (i.e. speedy) can reuse these names, and then call
 * the original names.  We do this for two reasons: 1) we don't want to change
 * the original API, and 2) we want to add a shim, using the original names and
 * still call these routines.
 *
 * Original users of this API and the libsonic library need to do nothing.  The
 * original behavior remains.
 *
 * A new user that add some additional functionality above this library (a shim)
 * should #define SONIC_INTERNAL before including this file, undefine all these
 * symbols and call the sonicIntXXX functions directly.
 */
#define sonicCreateStream sonicIntCreateStream
#define sonicDestroyStream sonicIntDestroyStream
#define sonicGetSampleBits sonicIntGetSampleBits
#define sonicResetStream sonicIntResetStream
#define sonicSetStreamFormat sonicIntSetStreamFormat
#define sonicWriteFloatToStream sonicIntWriteFloatToStream
#define sonicWriteDoubleToStream sonicIntWriteDoubleToStream
#define sonicWriteShortToStream sonicIntWriteShortToStream
#define sonicWriteUnsignedCharToStream sonicIntWriteUnsignedCharToStream
#define sonicReadFloatFromStream sonicIntReadFloatFromStream
#define sonicReadDoubleFromStream sonicIntReadDoubleFromStream
#define sonicReadShortFromStream sonicIntReadShortFromStream
#define sonicReadUnsignedCharFromStream sonicIntReadUnsignedCharFromStream
#define sonicFlushStream sonicIntFlushStream
#define sonicSamplesAvailable sonicIntSamplesAvailable
#define sonicGetSpeed sonicIntGetSpeed
#define sonicSetSpeed sonicIntSetSpeed
#define sonicGetPitch sonicIntGetPitch
#define sonicSetPitch sonicIntSetPitch
#define sonicGetRate sonicIntGetRate
#define sonicSetRate sonicIntSetRate
#define sonicGetVolume sonicIntGetVolume
#define sonicSetVolume sonicIntSetVolume
#define sonicGetQuality sonicIntGetQuality
#define sonicSetQuality sonicIntSetQuality
#define sonicGetResamplerMode sonicIntGetResamplerMode
#define sonicSetResamplerMode sonicIntSetResamplerMode
#define sonicGetResamplerHistoryFrames sonicIntGetResamplerHistoryFrames
#define sonicSetResamplerSmoothingFrames sonicIntSetResamplerSmoothingFrames
#define sonicGetResamplerSmoothingFrames sonicIntGetResamplerSmoothingFrames
#define sonicSetResamplerHistoryFrames sonicIntSetResamplerHistoryFrames
#define sonicGetResamplerLookahead sonicIntGetResamplerLookahead
#define sonicGetPendingResamplerFrames sonicIntGetPendingResamplerFrames
#define sonicGetPendingInputFrames sonicIntGetPendingInputFrames
#define sonicGetTimeStretchLookahead sonicIntGetTimeStretchLookahead
#define sonicGetRemainingOutputFrames sonicIntGetRemainingOutputFrames
#define sonicGetSampleRate sonicIntGetSampleRate
#define sonicSetSampleRate sonicIntSetSampleRate
#define sonicGetNumChannels sonicIntGetNumChannels
#define sonicGetUserData sonicIntGetUserData
#define sonicSetUserData sonicIntSetUserData
#define sonicSetNumChannels sonicIntSetNumChannels
#define sonicChangeFloatSpeed sonicIntChangeFloatSpeed
#define sonicChangeDoubleSpeed sonicIntChangeDoubleSpeed
#define sonicChangeShortSpeed sonicIntChangeShortSpeed
#define sonicEnableNonlinearSpeedup sonicIntEnableNonlinearSpeedup
#define sonicSetDurationFeedbackStrength sonicIntSetDurationFeedbackStrength
#define sonicComputeSpectrogram sonicIntComputeSpectrogram
#define sonicGetSpectrogram sonicIntGetSpectrogram

#endif /* SONIC_INTERNAL */

/* Native-sample aliases for clients using the same precision as the library.
   They resolve to the fixed-signature functions; sonicGetSampleBits() can
   verify the precision of the linked library. */
#if SONIC_SAMPLE_BITS == 32
#define sonicWriteNativeToStream sonicWriteFloatToStream
#define sonicReadNativeFromStream sonicReadFloatFromStream
#else
#define sonicWriteNativeToStream sonicWriteDoubleToStream
#define sonicReadNativeFromStream sonicReadDoubleFromStream
#endif

/* This specifies the range of voice pitches we try to match. */
#ifndef SONIC_MIN_PITCH
#define SONIC_MIN_PITCH 65
#endif  /* SONIC_MIN_PITCH */
#ifndef SONIC_MAX_PITCH
#define SONIC_MAX_PITCH 400
#endif  /* SONIC_MAX_PITCH */

/* The following values are used to clamp inputs such as speed to sane values.
 */
#define SONIC_MIN_VOLUME 0.01f
#define SONIC_MAX_VOLUME 100.0f
#define SONIC_MIN_SPEED 0.05f
#define SONIC_MAX_SPEED 20.0f
#define SONIC_MIN_PITCH_SETTING 0.05f
#define SONIC_MAX_PITCH_SETTING 20.0f
#define SONIC_MIN_RATE 0.05f
#define SONIC_MAX_RATE 20.0f
#define SONIC_MIN_SAMPLE_RATE 1000
#define SONIC_MAX_SAMPLE_RATE 500000
#define SONIC_MIN_CHANNELS 1
#define SONIC_MAX_CHANNELS 32

/* These are used to down-sample some inputs to improve speed */
#define SONIC_AMDF_FREQ 4000

struct sonicStreamStruct;
typedef struct sonicStreamStruct* sonicStream;

/* Counts and capacities in this API are frames, not individual scalar
   values. Each frame contains numChannels interleaved samples. The float and
   double functions have the same signatures in both library builds.
   Unless documented otherwise, pass a live stream and valid sample buffers.
   Parameter setters clamp out-of-range values and ignore NaN, retaining the
   previous setting. Setting the same rate or pitch does not restart phase. */

/* Return the internal sample precision (32 or 64) of the linked library. */
int sonicGetSampleBits(void);

/* Create a sonic stream.  Return NULL only if we are out of memory and cannot
  allocate the stream. Set numChannels to 1 for mono, and 2 for stereo. */
sonicStream sonicCreateStream(int sampleRate, int numChannels);
/* Destroy the sonic stream. NULL is accepted. */
void sonicDestroyStream(sonicStream stream);
/* Discard buffered audio and reset timing, pitch history and resampler phase,
   preserving the stream format, controls, user data and allocated buffers.
   Use after seeking, a discontinuity or a processing failure; unlike flushing,
   creates no output. */
void sonicResetStream(sonicStream stream);
/* Change sample rate and channel count together, discarding buffered audio.
   Values are clamped as in sonicCreateStream. Return 1 on success, or 0
   if allocation fails (the old stream configuration and audio are retained).
   Calling with the current format still resets the stream. */
int sonicSetStreamFormat(sonicStream stream, int sampleRate, int numChannels);
/* Attach user data to the stream. */
void sonicSetUserData(sonicStream stream, void *userData);
/* Retrieve user data attached to the stream. */
void *sonicGetUserData(sonicStream stream);
/* Write finite floating-point audio. Values outside [-1, 1] are allowed
   and are not clipped to PCM limits by the floating-point core. Return 0 on
   failure, otherwise 1. All write functions accept NULL for a zero-frame
   block. Negative counts, unrepresentable counts and NULL buffers with
   positive counts are rejected before accessing the input. If processing
   fails (for example, an allocation failure during DSP), no partially
   processed output is exposed; earlier queued output remains readable. Reset
   or recreate the stream before processing more audio after such a failure.
   The integer APIs below have the same error contract. Sub-frame overlaps
   use fractional accounting; no silent adjustment of combined speed/pitch/
   rate is performed. */
int sonicWriteFloatToStream(sonicStream stream, const float* samples, int numSamples);
/* Native with a 64-bit build; a 32-bit build converts to float on input. */
int sonicWriteDoubleToStream(sonicStream stream, const double* samples, int numSamples);
/* Use this to write 16-bit data to be speed up or down into the stream.
   Return 0 on failure as above, otherwise 1. */
int sonicWriteShortToStream(sonicStream stream, const short* samples, int numSamples);
/* Use this to write 8-bit unsigned data to be speed up or down into the stream.
   Return 0 on failure as above, otherwise 1. */
int sonicWriteUnsignedCharToStream(sonicStream stream, const unsigned char* samples,
                                   int numSamples);
/* Use this to read floating point data out of the stream.  Sometimes no data
   will be available, and zero is returned, which is not an error condition. */
int sonicReadFloatFromStream(sonicStream stream, float* samples,
                             int maxSamples);
/* Read as double (native in the 64-bit build; float samples are widened in
   a 32-bit build). */
int sonicReadDoubleFromStream(sonicStream stream, double* samples, int maxSamples);
/* Use this to read 16-bit data out of the stream.  Sometimes no data will
   be available, and zero is returned, which is not an error condition. */
int sonicReadShortFromStream(sonicStream stream, short* samples,
                             int maxSamples);
/* Use this to read 8-bit unsigned data out of the stream.  Sometimes no data
   will be available, and zero is returned, which is not an error condition. */
int sonicReadUnsignedCharFromStream(sonicStream stream, unsigned char* samples,
                                    int maxSamples);
/* Force the sonic stream to generate output using whatever data it currently
   has.  No extra delay will be added to the output, but flushing in the middle
   of words could introduce distortion. Return 0 on failure or a NULL stream,
   otherwise 1. For a segment with fixed speed, pitch and rate, the final
   nominal frame count is rounded from the real input count / (speed * rate).
   If the effective resampler ratio (rate * pitch) remains constant across
   processing, a variable-tempo segment targets the rounded sum of real
   frames / (speed * rate) across writes. For either fixed or variable tempo,
   if the time-stretch buffer is already empty, flush emits only real pending
   resampler centers rather than manufacturing frames to reach that target.
   At a nonempty stretch tail, the existing overlap/copy scheduler can reuse
   a final real pitch period for unavailable terminal audio support; zero
   extension is used for analysis and FIR support, not as stretch audio.
   The final original sample need not appear unchanged. Output
   exceeding the currently earned duration is held until more input arrives
   or the segment is flushed. A successful flush clears the resampler phase
   and duration accounting for the next segment. After changing effective
   rate back to unity, pending resampler samples are processed through the
   FIR path until flush/reset. With a changing effective resampler ratio
   and pending time-stretch input, duration remains approximate. Dynamic
   parameter changes are not guaranteed to be sample-exact or click-free. Extreme ratios may produce audible artifacts;
   accurate length is not a guarantee of perceptual quality. */
int sonicFlushStream(sonicStream stream);
/* Return the number of frames currently available for reading. */
int sonicSamplesAvailable(sonicStream stream);
/* Get the speed of the stream. */
float sonicGetSpeed(sonicStream stream);
/* Set the speed of the stream. */
void sonicSetSpeed(sonicStream stream, float speed);
/* Get the pitch of the stream. */
float sonicGetPitch(sonicStream stream);
/* Set the pitch of the stream. */
void sonicSetPitch(sonicStream stream, float pitch);
/* Get the rate of the stream. */
float sonicGetRate(sonicStream stream);
/* Set the rate of the stream. */
void sonicSetRate(sonicStream stream, float rate);
/* Get the scaling factor of the stream. */
float sonicGetVolume(sonicStream stream);
/* Set the scaling factor of the stream. */
void sonicSetVolume(sonicStream stream, float volume);
/* Chord pitch is DEPRECATED.  AFAIK, it was never used by anyone.  These
   functions still exist to avoid breaking existing code. */
/* Get the chord pitch setting. */
int sonicGetChordPitch(sonicStream stream);
/* Set chord pitch mode on or off.  Default is off.  See the documentation
   page for a description of this feature. */
void sonicSetChordPitch(sonicStream stream, int useChordPitch);
/* Get the quality setting. */
int sonicGetQuality(sonicStream stream);
/* Set the "quality".  Default 0 is virtually as good as 1, but very much
 * faster. */
void sonicSetQuality(sonicStream stream, int quality);
/* Resampler selection is independent of the pitch-period search quality.
   The original kernel is the default. HANN uses a normalized adaptive
   low-pass FIR with a larger support and centered timing. HQ uses a wider
   Kaiser-windowed sinc FIR with a sharper transition. Selection is
   allowed before writing, after reset or after a successful flush (even
   with finalized output still queued). Returns 0 on invalid mode, NULL,
   processing failure or a different selection within an active segment. */
#define SONIC_RESAMPLER_LEGACY 0
#define SONIC_RESAMPLER_HANN 1
#define SONIC_RESAMPLER_HQ 2
int sonicGetResamplerMode(sonicStream stream);
int sonicSetResamplerMode(sonicStream stream, int mode);
/* Optional minimum history reserve for HANN/HQ, in post-stretch input frames.
   Default 0 retains only current FIR support; set >= ceil(baseRadius *
   max(1, plannedMaximumRateTimesPitch)) before writing to cover future
   ratio increases, including from unity. No effect on Legacy. Same segment
   boundary rules as mode selection; survives reset/format changes. Storage
   is allocated on demand, not preallocated by the setter. */
#define SONIC_MAX_RESAMPLER_HISTORY_FRAMES 76800
int sonicSetResamplerHistoryFrames(sonicStream stream, int frames);
int sonicGetResamplerHistoryFrames(sonicStream stream);
/* Opt-in bandwidth release in HANN/HQ, in emitted output frames. Default 0
   leaves the existing FIR unchanged; 1 is an immediate transition. When the
   requested low-pass cutoff rises, interpolate its value with a smoothstep
   ramp; a lower cutoff takes effect immediately to avoid deliberately
   widening the anti-alias filter. Radius, latency, phase step and duration
   are unchanged. This does not ramp speed/pitch/rate or guarantee click-free
   transitions. No effect on Legacy. Same segment-boundary rules as mode
   selection; survives reset/format changes. No additional buffer allocation. */
#define SONIC_MAX_RESAMPLER_SMOOTHING_FRAMES 65536
int sonicSetResamplerSmoothingFrames(sonicStream stream, int frames);
int sonicGetResamplerSmoothingFrames(sonicStream stream);
/* Nominal future FIR support at the current effective ratio and mode, in
   post-stretch input frames. Zero for an inactive unity bypass. Not total
   latency, nor a prediction of the number of input frames before output. */
int sonicGetResamplerLookahead(sonicStream stream);
/* Real pending post-stretch input frames; excludes retained past history. */
int sonicGetPendingResamplerFrames(sonicStream stream);
/* Original input frames queued for time stretching, in the input domain. */
int sonicGetPendingInputFrames(sonicStream stream);
/* Nominal analysis window in original input frames at the queued stretch
   speed (or current setting if empty); zero for unity bypass. Not total latency. */
int sonicGetTimeStretchLookahead(sonicStream stream);
/* Number of output frames remaining to read after a successful flush with no
   further input or parameter changes, including already available output.
   Predictable for a constant effective FIR ratio (subject to successful DSP)
   and for a variable FIR ratio with no unstretched input. Any segment with
   empty time-stretch input reports only real pending output, even if the
   nominal duration is longer. Returns -1 if not predictable or if invalid,
   failed, analysis-only or too large. Does not perform DSP. */
int sonicGetRemainingOutputFrames(sonicStream stream);
/* Get the sample rate of the stream. */
int sonicGetSampleRate(sonicStream stream);
/* Set the sample rate, discarding buffered audio on success. For an explicit
   success/failure result use sonicSetStreamFormat. */
void sonicSetSampleRate(sonicStream stream, int sampleRate);
/* Get the number of channels. */
int sonicGetNumChannels(sonicStream stream);
/* Set the channel count, discarding buffered audio on success. For an explicit
   success/failure result use sonicSetStreamFormat. */
void sonicSetNumChannels(sonicStream stream, int numChannels);
/* Legacy in-place, non-streaming interfaces. The caller must allocate enough
   space for BOTH input and all processed output (which may be longer than the
   input when slowing down). These original signatures cannot verify capacity.
   Prefer the streaming API when the output size is not known. Returns the
   number of output frames, or 0 on failure. useChordPitch is deprecated. */
int sonicChangeFloatSpeed(float* samples, int numSamples, float speed,
                          float pitch, float rate, float volume,
                          int useChordPitch, int sampleRate, int numChannels);
int sonicChangeShortSpeed(short* samples, int numSamples, float speed,
                          float pitch, float rate, float volume,
                          int useChordPitch, int sampleRate, int numChannels);
/* Capacity-checked double-precision in-place interface. capacitySamples is the
   total available space in frames, NOT the number of scalar double values.
   Returns the number of output frames, or 0 (leaving samples unmodified) on
   failure or insufficient capacity. Native in the 64-bit library build. */
int sonicChangeDoubleSpeed(double* samples, int numSamples, int capacitySamples,
                           float speed, float pitch, float rate, float volume,
                           int useChordPitch, int sampleRate, int numChannels);

#ifdef SONIC_SPECTROGRAM
/*
This code generates high quality spectrograms from sound samples, using
Time-Aliased-FFTs as described at:

    https://github.com/waywardgeek/spectrogram

Basically, two adjacent pitch periods are overlap-added to create a sound
sample that accurately represents the speech sound at that moment in time.
This set of samples is converted to a spetral line using an FFT, and the result
is saved as a single spectral line at that moment in time.  The resulting
spectral lines vary in resolution (it is equal to the number of samples in the
pitch period), and the spacing of spectral lines also varies (proportional to
the numver of samples in the pitch period).

To generate a bitmap, linear interpolation is used to render the grayscale
value at any particular point in time and frequency.
*/

#define SONIC_MAX_SPECTRUM_FREQ 5000

struct sonicSpectrogramStruct;
struct sonicBitmapStruct;
typedef struct sonicSpectrogramStruct* sonicSpectrogram;
typedef struct sonicBitmapStruct* sonicBitmap;

/* sonicBitmap objects represent spectrograms as grayscale bitmaps where each
   pixel is from 0 (black) to 255 (white).  Bitmaps are rows*cols in size.
   Rows are indexed top to bottom and columns are indexed left to right */
struct sonicBitmapStruct {
  unsigned char* data;
  int numRows;
  int numCols;
};

/* Enable coomputation of a spectrogram on the fly. */
void sonicComputeSpectrogram(sonicStream stream);

/* Get the spectrogram. */
sonicSpectrogram sonicGetSpectrogram(sonicStream stream);

/* Create an empty spectrogram. Called automatically if sonicComputeSpectrogram
   has been called. */
sonicSpectrogram sonicCreateSpectrogram(int sampleRate);

/* Destroy the spectrotram.  This is called automatically when calling
   sonicDestroyStream. */
void sonicDestroySpectrogram(sonicSpectrogram spectrogram);

/* Convert the spectrogram to a bitmap. Caller must destroy bitmap when done. */
sonicBitmap sonicConvertSpectrogramToBitmap(sonicSpectrogram spectrogram,
                                            int numRows, int numCols);

/* Destroy a bitmap returned by sonicConvertSpectrogramToBitmap. */
void sonicDestroyBitmap(sonicBitmap bitmap);

int sonicWritePGM(sonicBitmap bitmap, char* fileName);

/* Add two pitch periods worth of samples to the spectrogram.  There must be
   2*period samples.  Time should advance one pitch period for each call to
   this function. */
void sonicAddPitchPeriodToSpectrogram(sonicSpectrogram spectrogram,
                                      short* samples, int numSamples,
                                      int numChannels);
#endif  /* SONIC_SPECTROGRAM */

#ifdef __cplusplus
}
#endif

#endif  /* SONIC_H_ */
