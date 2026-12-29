/* Sonic library
   Copyright 2010
   Bill Cox
   This file is part of the Sonic Library.

   This file is licensed under the Apache 2.0 license.
   Modified for SonicFloat: selectable floating-point sample processing.
*/

#include "sonic.h"

#include <float.h>
#include <limits.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#define CLAMP(val, min, max) \
  ((val) < (min) ? (min) : (val) > (max) ? (max) : (val))

/* The number of points to use in the sinc FIR filter for resampling. */
#define SINC_FILTER_POINTS \
  12 /* I am not able to hear improvement with higher N. */
#define SINC_TABLE_SIZE 601

/* Original Hann-windowed sinc kernel, evaluated at the same 50 grid points
   per sample interval (x = k / 50, k = 0..600) as Bill Cox's integer table:

     w = 0.5 * (1 - cos(2 * pi * x / N))
     y = pi * (x - N / 2)
     coefficient = w * (y == 0 ? 1 : sin(y) / y)

   N = 12. The following normalized, precomputed double coefficients use
   the kernel's exact symmetry and exact zeros at noncentral integer taps.
   No PCM/fixed-point scaling is applied. Both native sample precisions use
   this read-only table and double accumulation, without runtime generation. */
static const double sincTable[SINC_TABLE_SIZE] = {
    0.0, -9.1629706516879277e-08, -7.3402604959186049e-07,
    -2.4773878210209064e-06, -5.8646253225354458e-06, -1.1424008314807807e-05,
    -1.9661853197172445e-05, -3.1055311555995372e-05, -4.6045322128614748e-05,
    -6.5029787707933647e-05, -8.835703755953882e-05, -0.00011631963454096122,
    -0.00014914858430623308, -0.00018700800175586063, -0.00022999028726301197,
    -0.00027811186218390418, -0.00033130950975953114, -0.00038943736375490122,
    -0.00045226458308130461, -0.00051947374622905869, -0.00059065999462797633,
    -0.00066533094907701923, -0.00074290741817200582, -0.0008227249122416616,
    -0.00090403597070959536, -0.00098601330506667092, -0.0010677537537996616,
    -0.0011482830397135082, -0.0012265613141432153, -0.0013014894666142627,
    -0.0013719161726154167, -0.0014366456463328911, -0.0014944460594980657,
    -0.0015440585819596485, -0.001584206994243249, -0.0016136078172426262,
    -0.0016309808993336735, -0.0016350603966483663, -0.0016246060780255337,
    -0.0015984148822986146, -0.0015553326521191883, -0.001494265965475148,
    -0.0014141939834709872, -0.0013141802308175524, -0.0011933842238510495,
    -0.0010510728597840481, -0.00088663148030131503, -0.00069957452256103276,
    -0.00048955567116027083, -0.00025637742567540981, 0.0,
    0.00027945052812744015, 0.00058167489628690192, 0.00090619424083778182,
    0.0012523446564681111, 0.0016192727992812687, 0.0020059325960173576,
    0.0024110831166632755, 0.0028332876618947884, 0.0032709141105395014,
    0.003722136565582962, 0.0041849383301893976, 0.0046571162378116681,
    0.0051362863527548335, 0.005619891049577279, 0.0061052074715001545,
    0.0065893573595973151, 0.0070693182359947036, 0.0075419359156714298,
    0.008003938312768074, 0.008451950498624735, 0.008882510960136961,
    0.0092920889984871025, 0.009677103199928391, 0.010033940902123142,
    0.010358978571612684, 0.010648603000376759, 0.010899233222171687,
    0.011107343042468656, 0.011269484069391779, 0.011382309127124691,
    0.011442595927858526, 0.011447270873532166, 0.011393432854407014,
    0.011278376907958455, 0.011099617598686929, 0.010854911977283221,
    0.010542281976150024, 0.010160036097609758, 0.0097067902512328278,
    0.0091814875976197283, 0.0085834172576709968, 0.0079122317488930748,
    0.0071679630136127605, 0.0063510369081121437, 0.0054622860266370522,
    0.0045029607399724681, 0.0034747383347946844, 0.0023797301472917153,
    0.0012204865925583668, 0.0, -0.0012782948256177277,
    -0.0026105223877896442, -0.0039923706862350508, -0.005419097857671972,
    -0.006885541306158623, -0.008386129347586764, -0.0099148953803388628,
    -0.011465494581199482, -0.013031223112405826, -0.014605039812291153,
    -0.016179590328387818, -0.017747233638175736, -0.01930007088896022,
    -0.020829976474705539, -0.022328631254112274, -0.023787557800876321,
    -0.025198157563976795, -0.026551749803081042, -0.027839612151799469,
    -0.029053022649638743, -0.030183303072160189, -0.031221863378116367,
    -0.032160247082280109, -0.032990177353358269, -0.033703603627858555,
    -0.034292748523108499, -0.034750154825866859, -0.035068732327167638,
    -0.03524180426924485, -0.035263153166641435, -0.035127065760949559,
    -0.034828376867092531, -0.034362511868670051, -0.033725527620671651,
    -0.032914151519835198, -0.031925818506100427, -0.030758705762989016,
    -0.029411764890331, -0.027884751329551281, -0.026178250829714204,
    -0.024293702751684181, -0.022233420018072648, -0.020000605528078173,
    -0.017599364868849977, -0.015034715168578607, -0.012312589951090887,
    -0.0094398398672535296, -0.006424229194906139, -0.0032744280162961019,
    0.0, 0.0033886142669739888, 0.0068801184318869092,
    0.010462386028896429, 0.01412249062641947, 0.017846740443363072,
    0.021620717387398153, 0.025429320447317529, 0.029256813350292465,
    0.033086876373629129, 0.036902662179515128, 0.040686855520348349,
    0.044421736641642028, 0.048089248189313559, 0.051671065408476193,
    0.055148669401772515, 0.05850342319690767, 0.061716650355450958,
    0.064769715838273637, 0.06764410882726897, 0.0703215271883392,
    0.072783963247121441, 0.075013790536633138, 0.076993851165030561,
    0.078707543442050193, 0.080138909394514291, 0.081272721794581837,
    0.082094570319270477, 0.082590946456206266, 0.082749326768618708,
    0.082558254132318071, 0.082007416558798341, 0.081087723221719671,
    0.079791377308847236, 0.078111945328067922, 0.076044422504359305,
    0.073585293914543937, 0.070732591018297417, 0.067485943257171277,
    0.063846624408296124, 0.05981759339591889, 0.055403529281926406,
    0.050610860175988023, 0.045447785826815607, 0.039924293678246285,
    0.034052168197299025, 0.027844993305976257, 0.021318147774264551,
    0.014488793458457409, 0.0073758562964545242, 0.0,
    -0.0076164075872281528, -0.015449335467266127, -0.023473137772930138,
    -0.031660609301779753, -0.039983048210070704, -0.048410325747391909,
    -0.056910962882331322, -0.065452213639426632, -0.074000154937870766,
    -0.082519782693180638, -0.090975113914337408, -0.099329294500988125,
    -0.10754471241819782, -0.11558311590017026, -0.12340573630934586,
    -0.13097341525354889, -0.13824673554140429, -0.14518615553528863,
    -0.15175214644162577, -0.15790533206057145, -0.16360663050106269,
    -0.16881739735299797, -0.17349956979596828, -0.17761581111361602,
    -0.18112965507435574, -0.18400564963296448, -0.18620949940342604,
    -0.18770820635148355, -0.18847020815560805, -0.18846551368756359,
    -0.18766583506845336, -0.18604471576305742, -0.18357765418441963,
    -0.18024222229199027, -0.17601817868014699, -0.17088757566957832,
    -0.16483485993175045, -0.15784696619646837, -0.1499134036142768,
    -0.14102633436910803, -0.13118064416202466, -0.12037400421411143,
    -0.1086069244653592, -0.095882797676744722, -0.082207934174425429,
    -0.067591587008038564, -0.052045967329256738, -0.035586249832035684,
    -0.018230568132080141, 0.0, 0.019081457599903946,
    0.038986923675262949, 0.059686678547438247, 0.081148219302797975,
    0.10333632524827502, 0.12621313322772904, 0.1497382226175473,
    0.17386870978241642, 0.19855935173515638, 0.22376265870838521,
    0.24942901531041561, 0.27550680990361925, 0.30194257181039597,
    0.32868111592025478, 0.35566569424122269, 0.38283815391024817,
    0.41013910115029262, 0.43750807063681901, 0.46488369971319865,
    0.49220390687356641, 0.51940607391265758, 0.54642723112553349,
    0.5732042449256316, 0.59967400723761966, 0.62577362601184794,
    0.65144061620013938, 0.67661309052795249, 0.70122994939591132,
    0.72523106924414527, 0.74855748871586492, 0.77115159196222849,
    0.7929572884385967, 0.81392018855295589, 0.83398777454033846,
    0.85310956595264587, 0.87123727917114446, 0.88832498036917318,
    0.9043292313750011, 0.91920922790943838, 0.93292692969941227,
    0.94544718199738675, 0.95673782806693031, 0.96676981222696556,
    0.97551727308099445, 0.98295762659289232, 0.98907163870744075,
    0.99384348725157035, 0.99726081289111423, 0.99931475895759292,
    1.0, 0.99931475895759292, 0.99726081289111423,
    0.99384348725157035, 0.98907163870744075, 0.98295762659289232,
    0.97551727308099445, 0.96676981222696556, 0.95673782806693031,
    0.94544718199738675, 0.93292692969941227, 0.91920922790943838,
    0.9043292313750011, 0.88832498036917318, 0.87123727917114446,
    0.85310956595264587, 0.83398777454033846, 0.81392018855295589,
    0.7929572884385967, 0.77115159196222849, 0.74855748871586492,
    0.72523106924414527, 0.70122994939591132, 0.67661309052795249,
    0.65144061620013938, 0.62577362601184794, 0.59967400723761966,
    0.5732042449256316, 0.54642723112553349, 0.51940607391265758,
    0.49220390687356641, 0.46488369971319865, 0.43750807063681901,
    0.41013910115029262, 0.38283815391024817, 0.35566569424122269,
    0.32868111592025478, 0.30194257181039597, 0.27550680990361925,
    0.24942901531041561, 0.22376265870838521, 0.19855935173515638,
    0.17386870978241642, 0.1497382226175473, 0.12621313322772904,
    0.10333632524827502, 0.081148219302797975, 0.059686678547438247,
    0.038986923675262949, 0.019081457599903946, 0.0,
    -0.018230568132080141, -0.035586249832035684, -0.052045967329256738,
    -0.067591587008038564, -0.082207934174425429, -0.095882797676744722,
    -0.1086069244653592, -0.12037400421411143, -0.13118064416202466,
    -0.14102633436910803, -0.1499134036142768, -0.15784696619646837,
    -0.16483485993175045, -0.17088757566957832, -0.17601817868014699,
    -0.18024222229199027, -0.18357765418441963, -0.18604471576305742,
    -0.18766583506845336, -0.18846551368756359, -0.18847020815560805,
    -0.18770820635148355, -0.18620949940342604, -0.18400564963296448,
    -0.18112965507435574, -0.17761581111361602, -0.17349956979596828,
    -0.16881739735299797, -0.16360663050106269, -0.15790533206057145,
    -0.15175214644162577, -0.14518615553528863, -0.13824673554140429,
    -0.13097341525354889, -0.12340573630934586, -0.11558311590017026,
    -0.10754471241819782, -0.099329294500988125, -0.090975113914337408,
    -0.082519782693180638, -0.074000154937870766, -0.065452213639426632,
    -0.056910962882331322, -0.048410325747391909, -0.039983048210070704,
    -0.031660609301779753, -0.023473137772930138, -0.015449335467266127,
    -0.0076164075872281528, 0.0, 0.0073758562964545242,
    0.014488793458457409, 0.021318147774264551, 0.027844993305976257,
    0.034052168197299025, 0.039924293678246285, 0.045447785826815607,
    0.050610860175988023, 0.055403529281926406, 0.05981759339591889,
    0.063846624408296124, 0.067485943257171277, 0.070732591018297417,
    0.073585293914543937, 0.076044422504359305, 0.078111945328067922,
    0.079791377308847236, 0.081087723221719671, 0.082007416558798341,
    0.082558254132318071, 0.082749326768618708, 0.082590946456206266,
    0.082094570319270477, 0.081272721794581837, 0.080138909394514291,
    0.078707543442050193, 0.076993851165030561, 0.075013790536633138,
    0.072783963247121441, 0.0703215271883392, 0.06764410882726897,
    0.064769715838273637, 0.061716650355450958, 0.05850342319690767,
    0.055148669401772515, 0.051671065408476193, 0.048089248189313559,
    0.044421736641642028, 0.040686855520348349, 0.036902662179515128,
    0.033086876373629129, 0.029256813350292465, 0.025429320447317529,
    0.021620717387398153, 0.017846740443363072, 0.01412249062641947,
    0.010462386028896429, 0.0068801184318869092, 0.0033886142669739888,
    0.0, -0.0032744280162961019, -0.006424229194906139,
    -0.0094398398672535296, -0.012312589951090887, -0.015034715168578607,
    -0.017599364868849977, -0.020000605528078173, -0.022233420018072648,
    -0.024293702751684181, -0.026178250829714204, -0.027884751329551281,
    -0.029411764890331, -0.030758705762989016, -0.031925818506100427,
    -0.032914151519835198, -0.033725527620671651, -0.034362511868670051,
    -0.034828376867092531, -0.035127065760949559, -0.035263153166641435,
    -0.03524180426924485, -0.035068732327167638, -0.034750154825866859,
    -0.034292748523108499, -0.033703603627858555, -0.032990177353358269,
    -0.032160247082280109, -0.031221863378116367, -0.030183303072160189,
    -0.029053022649638743, -0.027839612151799469, -0.026551749803081042,
    -0.025198157563976795, -0.023787557800876321, -0.022328631254112274,
    -0.020829976474705539, -0.01930007088896022, -0.017747233638175736,
    -0.016179590328387818, -0.014605039812291153, -0.013031223112405826,
    -0.011465494581199482, -0.0099148953803388628, -0.008386129347586764,
    -0.006885541306158623, -0.005419097857671972, -0.0039923706862350508,
    -0.0026105223877896442, -0.0012782948256177277, 0.0,
    0.0012204865925583668, 0.0023797301472917153, 0.0034747383347946844,
    0.0045029607399724681, 0.0054622860266370522, 0.0063510369081121437,
    0.0071679630136127605, 0.0079122317488930748, 0.0085834172576709968,
    0.0091814875976197283, 0.0097067902512328278, 0.010160036097609758,
    0.010542281976150024, 0.010854911977283221, 0.011099617598686929,
    0.011278376907958455, 0.011393432854407014, 0.011447270873532166,
    0.011442595927858526, 0.011382309127124691, 0.011269484069391779,
    0.011107343042468656, 0.010899233222171687, 0.010648603000376759,
    0.010358978571612684, 0.010033940902123142, 0.009677103199928391,
    0.0092920889984871025, 0.008882510960136961, 0.008451950498624735,
    0.008003938312768074, 0.0075419359156714298, 0.0070693182359947036,
    0.0065893573595973151, 0.0061052074715001545, 0.005619891049577279,
    0.0051362863527548335, 0.0046571162378116681, 0.0041849383301893976,
    0.003722136565582962, 0.0032709141105395014, 0.0028332876618947884,
    0.0024110831166632755, 0.0020059325960173576, 0.0016192727992812687,
    0.0012523446564681111, 0.00090619424083778182, 0.00058167489628690192,
    0.00027945052812744015, 0.0, -0.00025637742567540981,
    -0.00048955567116027083, -0.00069957452256103276, -0.00088663148030131503,
    -0.0010510728597840481, -0.0011933842238510495, -0.0013141802308175524,
    -0.0014141939834709872, -0.001494265965475148, -0.0015553326521191883,
    -0.0015984148822986146, -0.0016246060780255337, -0.0016350603966483663,
    -0.0016309808993336735, -0.0016136078172426262, -0.001584206994243249,
    -0.0015440585819596485, -0.0014944460594980657, -0.0014366456463328911,
    -0.0013719161726154167, -0.0013014894666142627, -0.0012265613141432153,
    -0.0011482830397135082, -0.0010677537537996616, -0.00098601330506667092,
    -0.00090403597070959536, -0.0008227249122416616, -0.00074290741817200582,
    -0.00066533094907701923, -0.00059065999462797633, -0.00051947374622905869,
    -0.00045226458308130461, -0.00038943736375490122, -0.00033130950975953114,
    -0.00027811186218390418, -0.00022999028726301197, -0.00018700800175586063,
    -0.00014914858430623308, -0.00011631963454096122, -8.835703755953882e-05,
    -6.5029787707933647e-05, -4.6045322128614748e-05, -3.1055311555995372e-05,
    -1.9661853197172445e-05, -1.1424008314807807e-05, -5.8646253225354458e-06,
    -2.4773878210209064e-06, -7.3402604959186049e-07, -9.1629706516879277e-08,
    0.0,
};

/* These functions allocate out of a static array rather than calling
   calloc/realloc/free if the NO_MALLOC flag is defined.  Otherwise, call
   calloc/realloc/free as usual.  This is useful for running on small
   microcontrollers. */
#ifndef SONIC_NO_MALLOC

/* Just call calloc. */
static void* sonicCalloc(int num, int size) { return calloc(num, size); }

/* Just call realloc */
static void* sonicRealloc(void* p, int oldNum, int newNum, int size) {
  return realloc(p, (size_t)newNum * size);
}

/* Just call free. */
static void sonicFree(void* p) { free(p); }

#else

#ifndef SONIC_MAX_MEMORY
/* Default static arena size; float and double buffers need more memory. */
#define SONIC_MAX_MEMORY (16 * 1024 * (SONIC_SAMPLE_BITS / 16))
#endif

/* This static buffer is used to hold data allocated for the sonicStream struct
   and its buffers.  There should never be more than one sonicStream in use at a
   time when using SONIC_NO_MALLOC mode.  Calls to realloc move the data to the
   end of memoryBuffer.  Calls to free reset the memory buffer to empty. */
typedef union {
  void* pointer;
  double value;
} sonicMemoryAlignment;
static sonicMemoryAlignment memoryBufferAligned[
    (SONIC_MAX_MEMORY + sizeof(sonicMemoryAlignment) - 1) /
    sizeof(sonicMemoryAlignment)];
static unsigned char* memoryBuffer = (unsigned char*)memoryBufferAligned;
static size_t memoryBufferPos = 0;

static size_t alignedArenaOffset(size_t offset) {
  size_t alignment = sizeof(sonicMemoryAlignment);
  return (offset + alignment - 1) / alignment * alignment;
}

/* Check the next allocation without modifying the arena. */
static int arenaFit(size_t* offset, size_t len) {
  size_t aligned = alignedArenaOffset(*offset);
  if (aligned > SONIC_MAX_MEMORY || len > SONIC_MAX_MEMORY - aligned) {
    return 0;
  }
  *offset = aligned + len;
  return 1;
}

/* Allocate elements from a static memory buffer. */
static void* sonicCalloc(int num, int size) {
  size_t len = (size_t)num * size;
  size_t offset = alignedArenaOffset(memoryBufferPos);
  unsigned char* p;

  if (offset > SONIC_MAX_MEMORY || len > SONIC_MAX_MEMORY - offset) {
    return 0;
  }
  p = memoryBuffer + offset;
  memoryBufferPos = offset + len;
  memset(p, 0, len);
  return p;
}

/* Preferably, SONIC_MAX_MEMORY has been set large enough that this is never
 * called. */
static void* sonicRealloc(void* p, int oldNum, int newNum, int size) {
  if (newNum <= oldNum) {
    return p;
  }
  void* newBuffer = sonicCalloc(newNum, size);
  if (newBuffer == NULL) {
    return NULL;
  }
  memcpy(newBuffer, p, (size_t)oldNum * size);
  return newBuffer;
}

/* Reset memoryBufferPos to 0.  We asssume all data is freed at the same time.
 */
static void sonicFree(void* p) { memoryBufferPos = 0; }

#endif

struct sonicStreamStruct {
#ifdef SONIC_SPECTROGRAM
  sonicSpectrogram spectrogram;
#endif /* SONIC_SPECTROGRAM */
  sonicSample* inputBuffer;
  sonicSample* outputBuffer;
  sonicSample* pitchBuffer;
  sonicSample* downSampleBuffer;
  void* userData;
  float speed;
  float volume;
  float pitch;
  float rate;
  /* The point of the following 3 new variables is to gracefully handle rapidly
     changing input speed.

     samplePeriod is just 1.0/sampleRate.  It is used in accumulating
     inputPlayTime, which is how long we expect the total time should be to play
     the current input samples in the input buffer.  timeError keeps track of
     the error in play time created when playing < 2.0X speed, where we either
     insert or delete a whole pitch period.  This can cause the output generated
     from the input to be off in play time by up to a pitch period.  timeError
     replaces PICOLA's concept of the number of samples to play unmodified after
     a pitch period insertion or deletion.  If speeding up, and the error is >=
     0.0, then remove a pitch period, and play samples unmodified until
     timeError is >= 0 again.  If slowing down, and the error is <= 0.0,
     then add a pitch period, and play samples unmodified until timeError is <=
     0 again. */
  double samplePeriod; /* How long each output sample takes to play. */
  /* How long we expect the entire input buffer to take to play. */
  double inputPlayTime;
  /* The difference in when the latest output sample was played vs when we
   * wanted.  */
  double timeError;
  int processingFailed; /* Reset required after incomplete DSP processing. */
  uint64_t ratePhase; /* Q16.48 phase relative to the current input frame. */
  double overlapRemainder; /* Fractional overlap frames, carried across writes. */
  int overlapMode; /* -1 slow outer regime, 1 fast outer regime, 0 ordinary. */
  uint64_t durationInputFrames; /* Actual input, never synthetic flush padding. */
  uint64_t durationReadFrames;  /* Current fixed-parameter segment only. */
  int durationPrefix; /* Already finalized frames from an earlier segment. */
  int durationVariable; /* Changed speed, pitch or rate since segment start. */
  int flushing;
  int flushLimit; /* Final queue size; applies after resampling. */
  int quality;
  int numChannels;
  int inputBufferSize;
  int pitchBufferSize;
  int outputBufferSize;
  int numInputSamples;
  int numOutputSamples;
  int numPitchSamples;
  int resamplerMode;
  int pitchHistory; /* Already consumed frames retained for the centered FIR. */
  int minPeriod;
  int maxPeriod;
  int maxRequired;
  int remainingInputToCopy;
  int sampleRate;
  int prevPeriod;
  double prevMinDiff;
};

/* Report the linked library's actual compile-time sample precision. */
int sonicGetSampleBits(void) { return SONIC_SAMPLE_BITS; }

/* Attach user data to the stream. */
void sonicSetUserData(sonicStream stream, void* userData) {
  stream->userData = userData;
}

/* Retrieve user data attached to the stream. */
void* sonicGetUserData(sonicStream stream) { return stream->userData; }

#ifdef SONIC_SPECTROGRAM

/* Private cross-file helper; both objects are built at the same precision. */
void sonicAddNativePitchPeriodToSpectrogram(sonicSpectrogram spectrogram,
                                             const sonicSample* samples,
                                             int numSamples, int numChannels);

/* Compute a spectrogram on the fly. */
void sonicComputeSpectrogram(sonicStream stream) {
  stream->spectrogram = sonicCreateSpectrogram(stream->sampleRate);
  /* Force changeSpeed to be called to compute the spectrogram. */
  sonicSetSpeed(stream, 2.0);
}

/* Get the spectrogram. */
sonicSpectrogram sonicGetSpectrogram(sonicStream stream) {
  return stream->spectrogram;
}

#endif

/* Scale floating-point samples without clipping at full scale. */
static void scaleSamples(sonicSample* samples, int numSamples, float volume) {
  while (numSamples--) {
    *samples *= volume;
    samples++;
  }
}

/* Get the speed of the stream. */
float sonicGetSpeed(sonicStream stream) { return stream->speed; }

/* Set the speed of the stream. */
void sonicSetSpeed(sonicStream stream, float speed) {
  if (speed != speed) return;
  speed = CLAMP(speed, SONIC_MIN_SPEED, SONIC_MAX_SPEED);
  if (speed != stream->speed) {
    if (stream->durationInputFrames != 0) stream->durationVariable = 1;
    stream->speed = speed;
  }
}

/* Get the pitch of the stream. */
float sonicGetPitch(sonicStream stream) { return stream->pitch; }

/* Set the pitch of the stream. */
void sonicSetPitch(sonicStream stream, float pitch) {
  if (pitch != pitch) return;
  pitch = CLAMP(pitch, SONIC_MIN_PITCH_SETTING, SONIC_MAX_PITCH_SETTING);
  if (pitch != stream->pitch) {
    if (stream->durationInputFrames != 0) stream->durationVariable = 1;
    stream->pitch = pitch;
    stream->ratePhase = 0;
  }
}

/* Get the rate of the stream. */
float sonicGetRate(sonicStream stream) { return stream->rate; }

/* Set the playback rate of the stream. This scales pitch and speed at the same
   time. */
void sonicSetRate(sonicStream stream, float rate) {
  if (rate != rate) return;
  rate = CLAMP(rate, SONIC_MIN_RATE, SONIC_MAX_RATE);
  if (rate != stream->rate) {
    if (stream->durationInputFrames != 0) stream->durationVariable = 1;
    stream->rate = rate;
    stream->ratePhase = 0;
  }
}

/* DEPRECATED.  Get the vocal chord pitch setting. */
int sonicGetChordPitch(sonicStream stream) { return 0; }

/* DEPRECATED. Set the vocal chord mode for pitch computation.  Default is off.
 */
void sonicSetChordPitch(sonicStream stream, int useChordPitch) {}

/* Get the quality setting. */
int sonicGetQuality(sonicStream stream) { return stream->quality; }

/* Set the "quality".  Default 0 is virtually as good as 1, but very much
   faster. */
void sonicSetQuality(sonicStream stream, int quality) {
  stream->quality = quality != 0? 1 : 0;
}

int sonicGetResamplerMode(sonicStream stream) {
  return stream != NULL ? stream->resamplerMode : SONIC_RESAMPLER_LEGACY;
}

int sonicSetResamplerMode(sonicStream stream, int mode) {
  if (stream == NULL || stream->processingFailed ||
      (mode != SONIC_RESAMPLER_LEGACY && mode != SONIC_RESAMPLER_HANN)) return 0;
  if (stream->resamplerMode == mode) return 1;
  if (stream->durationInputFrames != 0 || stream->numInputSamples != 0 ||
      stream->numPitchSamples != 0 || stream->flushing) return 0;
  stream->resamplerMode = mode;
  return 1;
}

/* Get the scaling factor of the stream. */
float sonicGetVolume(sonicStream stream) { return stream->volume; }

/* Set the scaling factor of the stream. */
void sonicSetVolume(sonicStream stream, float volume) {
  if (volume == volume) stream->volume = CLAMP(volume, SONIC_MIN_VOLUME, SONIC_MAX_VOLUME);
}

/* Free stream buffers. */
static void freeStreamBuffers(sonicStream stream) {
  if (stream->inputBuffer != NULL) {
    sonicFree(stream->inputBuffer);
  }
  if (stream->outputBuffer != NULL) {
    sonicFree(stream->outputBuffer);
  }
  if (stream->pitchBuffer != NULL) {
    sonicFree(stream->pitchBuffer);
  }
  if (stream->downSampleBuffer != NULL) {
    sonicFree(stream->downSampleBuffer);
  }
}

/* Destroy the sonic stream. */
void sonicDestroyStream(sonicStream stream) {
  if (stream == NULL) return;
#ifdef SONIC_SPECTROGRAM
  if (stream->spectrogram != NULL) {
    sonicDestroySpectrogram(stream->spectrogram);
  }
#endif /* SONIC_SPECTROGRAM */
  freeStreamBuffers(stream);
  sonicFree(stream);
}

/* Compute the number of samples to skip to down-sample the input. */
static int computeSkip(sonicStream stream, int sampleRate) {
  int skip = 1;
  if (sampleRate > SONIC_AMDF_FREQ && stream->quality == 0) {
    skip = sampleRate / SONIC_AMDF_FREQ;
  }
  return skip;
}

/* Discard buffered audio without generating output or changing parameters. */
void sonicResetStream(sonicStream stream) {
  if (stream == NULL) return;
  stream->processingFailed = 0;
  stream->numInputSamples = 0;
  stream->numOutputSamples = 0;
  stream->numPitchSamples = 0;
  stream->pitchHistory = 0;
  stream->remainingInputToCopy = 0;
  stream->inputPlayTime = 0.0f;
  stream->timeError = 0.0f;
  stream->ratePhase = 0;
  stream->overlapMode = 0;
  stream->overlapRemainder = 0.5;
  stream->durationInputFrames = 0;
  stream->durationReadFrames = 0;
  stream->durationPrefix = 0;
  stream->durationVariable = 0;
  stream->flushing = 0;
  stream->flushLimit = 0;
  stream->prevPeriod = 0;
  stream->prevMinDiff = 0.0;
}

/* Allocate a complete new buffer set before replacing the old configuration.
   With the single-stream static arena, preflight the exact aligned layout
   before reusing the area after the stream structure. */
static int allocateStreamBuffers(sonicStream stream, int sampleRate,
                                 int numChannels) {
  int minPeriod = sampleRate / SONIC_MAX_PITCH;
  int maxPeriod = sampleRate / SONIC_MIN_PITCH;
  int maxRequired = 2 * maxPeriod;
  int bufferSize = maxRequired + (maxRequired >> 2);
  sonicSample* input = NULL;
  sonicSample* output = NULL;
  sonicSample* pitch = NULL;
  sonicSample* down = NULL;
#ifdef SONIC_NO_MALLOC
  size_t start = (size_t)((unsigned char*)stream - memoryBuffer) + sizeof(*stream);
  size_t end = start;
  size_t bytes = (size_t)bufferSize * numChannels * sizeof(sonicSample);
  if (!arenaFit(&end, bytes) || !arenaFit(&end, bytes) ||
      !arenaFit(&end, bytes) ||
      !arenaFit(&end, (size_t)maxRequired * sizeof(sonicSample))) {
    return 0;
  }
  memoryBufferPos = start;
#endif

  input = (sonicSample*)sonicCalloc(bufferSize, sizeof(sonicSample) * numChannels);
  if (input == NULL) goto failed;
  output = (sonicSample*)sonicCalloc(bufferSize, sizeof(sonicSample) * numChannels);
  if (output == NULL) goto failed;
  pitch = (sonicSample*)sonicCalloc(bufferSize, sizeof(sonicSample) * numChannels);
  if (pitch == NULL) goto failed;
  down = (sonicSample*)sonicCalloc(maxRequired, sizeof(sonicSample));
  if (down == NULL) goto failed;

#ifndef SONIC_NO_MALLOC
  freeStreamBuffers(stream);
#endif
  stream->inputBuffer = input;
  stream->outputBuffer = output;
  stream->pitchBuffer = pitch;
  stream->downSampleBuffer = down;
  stream->inputBufferSize = bufferSize;
  stream->outputBufferSize = bufferSize;
  stream->pitchBufferSize = bufferSize;
  stream->sampleRate = sampleRate;
  stream->samplePeriod = 1.0 / sampleRate;
  stream->numChannels = numChannels;
  stream->minPeriod = minPeriod;
  stream->maxPeriod = maxPeriod;
  stream->maxRequired = maxRequired;
  sonicResetStream(stream);
  return 1;

failed:
#ifndef SONIC_NO_MALLOC
  sonicFree(input);
  sonicFree(output);
  sonicFree(pitch);
  sonicFree(down);
#endif
  return 0;
}

/* Create a sonic stream.  Return NULL only if we are out of memory and cannot
   allocate the stream. */
sonicStream sonicCreateStream(int sampleRate, int numChannels) {
  sonicStream stream =
      (sonicStream)sonicCalloc(1, sizeof(struct sonicStreamStruct));

  sampleRate = CLAMP(sampleRate, SONIC_MIN_SAMPLE_RATE, SONIC_MAX_SAMPLE_RATE);
  numChannels = CLAMP(numChannels, SONIC_MIN_CHANNELS, SONIC_MAX_CHANNELS);
  if (stream == NULL) {
    return NULL;
  }
  if (!allocateStreamBuffers(stream, sampleRate, numChannels)) {
    sonicDestroyStream(stream);
    return NULL;
  }
  stream->speed = 1.0f;
  stream->pitch = 1.0f;
  stream->volume = 1.0f;
  stream->rate = 1.0f;
  stream->ratePhase = 0;
  stream->overlapMode = 0;
  stream->overlapRemainder = 0.5;
  stream->durationInputFrames = 0;
  stream->durationReadFrames = 0;
  stream->durationPrefix = 0;
  stream->durationVariable = 0;
  stream->flushing = 0;
  stream->flushLimit = 0;
  stream->quality = 0;
  return stream;
}

/* Get the sample rate of the stream. */
int sonicGetSampleRate(sonicStream stream) { return stream->sampleRate; }

/* Change both format parameters atomically, retaining audio on failure. */
int sonicSetStreamFormat(sonicStream stream, int sampleRate, int numChannels) {
  if (stream == NULL) return 0;
  sampleRate = CLAMP(sampleRate, SONIC_MIN_SAMPLE_RATE, SONIC_MAX_SAMPLE_RATE);
  numChannels = CLAMP(numChannels, SONIC_MIN_CHANNELS, SONIC_MAX_CHANNELS);
  if (sampleRate == stream->sampleRate && numChannels == stream->numChannels) {
    sonicResetStream(stream);
    return 1;
  }
  return allocateStreamBuffers(stream, sampleRate, numChannels);
}

/* Legacy setters retain their signatures and discard audio on success. */
void sonicSetSampleRate(sonicStream stream, int sampleRate) {
  if (stream != NULL) sonicSetStreamFormat(stream, sampleRate, stream->numChannels);
}

/* Get the number of channels. */
int sonicGetNumChannels(sonicStream stream) { return stream->numChannels; }

void sonicSetNumChannels(sonicStream stream, int numChannels) {
  if (stream != NULL) sonicSetStreamFormat(stream, stream->sampleRate, numChannels);
}

/* Keep all interleaved integer offsets representable, and all byte sizes
   within the maximum pointer difference (including on 32-bit hosts). */
static int frameLimit(int numChannels) {
  size_t byteLimit = (size_t)PTRDIFF_MAX / sizeof(sonicSample) / numChannels;
  int scalarLimit = INT_MAX / numChannels;
  return byteLimit < (size_t)scalarLimit ? (int)byteLimit : scalarLimit;
}

/* Check counts before addition, multiplication, or realloc. Do not modify
   the buffer or its capacity on failure. Preserve the usual growth policy
   except when the requested headroom would exceed the representable limit. */
static int enlargeBuffer(sonicSample** buffer, int* capacity, int used,
                         int additional, int numChannels) {
  int limit = frameLimit(numChannels);
  int required, newCapacity, growth;
  sonicSample* resized;
  if (additional < 0 || used < 0 || used > limit || additional > limit - used) {
    return 0;
  }
  required = used + additional;
  if (required <= *capacity) return 1;
  growth = (*capacity >> 1);
  newCapacity = *capacity;
  if (growth > limit - newCapacity || additional > limit - newCapacity - growth) {
    newCapacity = required;
  } else {
    newCapacity += growth + additional;
  }
  resized = (sonicSample*)sonicRealloc(*buffer, *capacity, newCapacity,
                                      sizeof(sonicSample) * numChannels);
  if (resized == NULL) return 0;
  *buffer = resized;
  *capacity = newCapacity;
  return 1;
}

static int enlargeOutputBufferIfNeeded(sonicStream stream, int numSamples) {
  return enlargeBuffer(&stream->outputBuffer, &stream->outputBufferSize,
                       stream->numOutputSamples, numSamples, stream->numChannels);
}

static int enlargeInputBufferIfNeeded(sonicStream stream, int numSamples) {
  return enlargeBuffer(&stream->inputBuffer, &stream->inputBufferSize,
                       stream->numInputSamples, numSamples, stream->numChannels);
}

/* Update stream->numInputSamples, and update stream->inputPlayTime.  Call this
   whenever adding samples to the input buffer, to keep track of total expected
   input play time accounting. */
static void updateNumInputSamples(sonicStream stream, int numSamples) {
  double speed = (double)stream->speed / stream->pitch;

  stream->numInputSamples += numSamples;
  stream->inputPlayTime += numSamples * stream->samplePeriod / speed;
}

/* Reserve space for an interleaved block without advancing the stream. */
static sonicSample* reserveInput(sonicStream stream, int numSamples) {
  if (!enlargeInputBufferIfNeeded(stream, numSamples)) {
    return NULL;
  }
  return stream->inputBuffer + stream->numInputSamples * stream->numChannels;
}

/* Add float samples to the input buffer without PCM quantization. */
static int addFloatSamplesToInputBuffer(sonicStream stream,
                                        const float* samples, int numSamples) {
  sonicSample* buffer;
  size_t count = (size_t)numSamples * stream->numChannels;

  if (numSamples == 0) return 1;
  buffer = reserveInput(stream, numSamples);
  if (buffer == NULL) return 0;
#if SONIC_SAMPLE_BITS == 32
  memcpy(buffer, samples, count * sizeof(*buffer));
#else
  while (count--) *buffer++ = *samples++;
#endif
  updateNumInputSamples(stream, numSamples);
  return 1;
}

/* Add double samples, preserving full precision in the 64-bit build. */
static int addDoubleSamplesToInputBuffer(sonicStream stream,
                                         const double* samples, int numSamples) {
  sonicSample* buffer;
  size_t count = (size_t)numSamples * stream->numChannels;

  if (numSamples == 0) return 1;
  buffer = reserveInput(stream, numSamples);
  if (buffer == NULL) return 0;
#if SONIC_SAMPLE_BITS == 64
  memcpy(buffer, samples, count * sizeof(*buffer));
#else
  while (count--) *buffer++ = (sonicSample)*samples++;
#endif
  updateNumInputSamples(stream, numSamples);
  return 1;
}

/* Explicit signed 16-bit PCM input uses the full asymmetric PCM range. */
static int addShortSamplesToInputBuffer(sonicStream stream,
                                        const short* samples, int numSamples) {
  sonicSample* buffer;
  size_t count = (size_t)numSamples * stream->numChannels;

  if (numSamples == 0) return 1;
  buffer = reserveInput(stream, numSamples);
  if (buffer == NULL) return 0;
  while (count--) *buffer++ = (sonicSample)(*samples++ / 32768.0);
  updateNumInputSamples(stream, numSamples);
  return 1;
}

/* Explicit unsigned 8-bit PCM input; code 128 represents silence. */
static int addUnsignedCharSamplesToInputBuffer(sonicStream stream,
                                               const unsigned char* samples,
                                               int numSamples) {
  sonicSample* buffer;
  size_t count = (size_t)numSamples * stream->numChannels;

  if (numSamples == 0) return 1;
  buffer = reserveInput(stream, numSamples);
  if (buffer == NULL) return 0;
  while (count--) *buffer++ = (sonicSample)((*samples++ - 128) / 128.0);
  updateNumInputSamples(stream, numSamples);
  return 1;
}

/* Remove input samples that we have already processed. */
static void removeInputSamples(sonicStream stream, int position) {
  int remainingSamples = stream->numInputSamples - position;

  if (remainingSamples > 0) {
    memmove(stream->inputBuffer,
            stream->inputBuffer + position * stream->numChannels,
            remainingSamples * sizeof(sonicSample) * stream->numChannels);
  }
  /* If we play 3/4ths of the samples, then the expected play time of the
     remaining samples is 1/4th of the original expected play time. */
  stream->inputPlayTime =
      (stream->inputPlayTime * remainingSamples) / stream->numInputSamples;
  stream->numInputSamples = remainingSamples;
}

/* Copy from the input buffer to the output buffer, and remove the samples from
   the input buffer. */
static int copyInputToOutput(sonicStream stream, int numSamples) {
  if (!enlargeOutputBufferIfNeeded(stream, numSamples)) {
    return 0;
  }
  memcpy(stream->outputBuffer + stream->numOutputSamples * stream->numChannels,
         stream->inputBuffer, numSamples * sizeof(sonicSample) * stream->numChannels);
  stream->numOutputSamples += numSamples;
  removeInputSamples(stream, numSamples);
  return 1;
}

/* Copy from samples to the output buffer */
static int copyToOutput(sonicStream stream, sonicSample* samples, int numSamples) {
  if (!enlargeOutputBufferIfNeeded(stream, numSamples)) {
    return 0;
  }
  memcpy(stream->outputBuffer + stream->numOutputSamples * stream->numChannels,
         samples, numSamples * sizeof(sonicSample) * stream->numChannels);
  stream->numOutputSamples += numSamples;
  return 1;
}

/* Spectrogram streams do not produce a normal audio output. Preserve the
   optional analysis mode rather than imposing an audio duration target. */
static int isSpectrogramStream(sonicStream stream) {
#ifdef SONIC_SPECTROGRAM
  return stream->spectrogram != NULL;
#else
  (void)stream;
  return 0;
#endif
}

static int fixedDurationActive(sonicStream stream) {
  return stream->durationInputFrames != 0 && !stream->durationVariable &&
         !isSpectrogramStream(stream);
}

/* For an unchanging segment, the requested duration is the real input
   count divided by speed*rate. Pitch alone must not change duration. The
   rounded target is evaluated from the cumulative counter, not per block.
   Earlier flushed-but-unread frames are kept separately. */
static double remainingDuration(sonicStream stream) {
  double target = floor((double)stream->durationInputFrames /
                        ((double)stream->speed * stream->rate) + 0.5);
  double remaining = target - (double)stream->durationReadFrames;
  if (remaining < 0.0) remaining = 0.0;
  return remaining + stream->durationPrefix;
}

static int availableOutput(sonicStream stream) {
  int available = stream->numOutputSamples;
  if (fixedDurationActive(stream)) {
    double remaining = remainingDuration(stream);
    if (remaining < available) available = (int)remaining;
  }
  return available;
}

/* Return the number of frames that can be read from the output buffer. */
static int readableSamples(sonicStream stream, const void* samples, int maxSamples,
                           size_t sampleSize) {
  int count;
  size_t limit;
  if (stream == NULL || samples == NULL || maxSamples <= 0) return 0;
  count = availableOutput(stream);
  if (count > maxSamples) count = maxSamples;
  /* The caller's sample type can be wider than the internal sample type. */
  limit = (size_t)PTRDIFF_MAX / sampleSize / stream->numChannels;
  return limit < (size_t)count ? (int)limit : count;
}

static void removeOutputSamples(sonicStream stream, int numSamples) {
  int remainingSamples = stream->numOutputSamples - numSamples;
  if (remainingSamples > 0) {
    memmove(stream->outputBuffer,
            stream->outputBuffer + numSamples * stream->numChannels,
            (size_t)remainingSamples * sizeof(sonicSample) * stream->numChannels);
  }
  stream->numOutputSamples = remainingSamples;
  if (fixedDurationActive(stream)) {
    int fromPrefix = numSamples < stream->durationPrefix ? numSamples : stream->durationPrefix;
    stream->durationPrefix -= fromPrefix;
    if ((uint64_t)(numSamples - fromPrefix) > UINT64_MAX - stream->durationReadFrames) {
      stream->durationVariable = 1;
    } else {
      stream->durationReadFrames += (uint64_t)(numSamples - fromPrefix);
    }
  }
}

/* Read floating-point data without an intermediate PCM conversion. */
int sonicReadFloatFromStream(sonicStream stream, float* samples,
                              int maxSamples) {
  int numSamples = readableSamples(stream, samples, maxSamples, sizeof(*samples));
  size_t count;
  if (numSamples == 0) return 0;
  count = (size_t)numSamples * stream->numChannels;
#if SONIC_SAMPLE_BITS == 32
  memcpy(samples, stream->outputBuffer, count * sizeof(*samples));
#else
  {
    const sonicSample* buffer = stream->outputBuffer;
    while (count--) *samples++ = (float)*buffer++;
  }
#endif
  removeOutputSamples(stream, numSamples);
  return numSamples;
}

int sonicReadDoubleFromStream(sonicStream stream, double* samples,
                               int maxSamples) {
  int numSamples = readableSamples(stream, samples, maxSamples, sizeof(*samples));
  size_t count;
  if (numSamples == 0) return 0;
  count = (size_t)numSamples * stream->numChannels;
#if SONIC_SAMPLE_BITS == 64
  memcpy(samples, stream->outputBuffer, count * sizeof(*samples));
#else
  {
    const sonicSample* buffer = stream->outputBuffer;
    while (count--) *samples++ = *buffer++;
  }
#endif
  removeOutputSamples(stream, numSamples);
  return numSamples;
}

/* Round to nearest PCM code and saturate only at an integer output boundary.
   The comparison also maps NaN to silence before any integer conversion. */
static int sampleToPcm(sonicSample sample, int scale) {
  double value;
  if (sample != sample) return 0;
  if (sample >= 1.0) return scale - 1;
  if (sample <= -1.0) return -scale;
  value = (double)sample * scale;
  value += value >= 0.0 ? 0.5 : -0.5;
  if (value >= scale - 1) return scale - 1;
  if (value <= -scale) return -scale;
  return (int)value;
}

int sonicReadShortFromStream(sonicStream stream, short* samples,
                              int maxSamples) {
  int numSamples = readableSamples(stream, samples, maxSamples, sizeof(*samples));
  size_t count;
  const sonicSample* buffer;
  if (numSamples == 0) return 0;
  count = (size_t)numSamples * stream->numChannels;
  buffer = stream->outputBuffer;
  while (count--) *samples++ = (short)sampleToPcm(*buffer++, 32768);
  removeOutputSamples(stream, numSamples);
  return numSamples;
}

int sonicReadUnsignedCharFromStream(sonicStream stream, unsigned char* samples,
                                     int maxSamples) {
  int numSamples = readableSamples(stream, samples, maxSamples, sizeof(*samples));
  size_t count;
  const sonicSample* buffer;
  if (numSamples == 0) return 0;
  count = (size_t)numSamples * stream->numChannels;
  buffer = stream->outputBuffer;
  while (count--) *samples++ = (unsigned char)(sampleToPcm(*buffer++, 128) + 128);
  removeOutputSamples(stream, numSamples);
  return numSamples;
}

/* Force the sonic stream to generate output using whatever data it currently
   has.  No extra delay will be added to the output, but flushing in the middle
   of words could introduce distortion. */
int sonicFlushStream(sonicStream stream) {
  int maxRequired, remainingSamples, expectedOutputSamples, fixedDuration, originalOutput;
  double speed, rate, target;
  if (stream == NULL || stream->processingFailed) return 0;
  maxRequired = stream->maxRequired;
  remainingSamples = stream->numInputSamples;
  originalOutput = stream->numOutputSamples;
  speed = (double)stream->speed / stream->pitch;
  rate = (double)stream->rate * stream->pitch;
  fixedDuration = fixedDurationActive(stream);
  if (!fixedDuration && remainingSamples == 0 && stream->numPitchSamples == 0) goto reset;
  if (fixedDuration) {
    target = remainingDuration(stream);
  } else {
    /* Parameter automation still uses the previous approximate contract. */
    target = stream->numOutputSamples +
             floor((remainingSamples / speed + stream->numPitchSamples -
                    stream->pitchHistory) / rate + 0.5);
  }
  if (!(target >= 0.0 && target <= frameLimit(stream->numChannels))) return 0;
  expectedOutputSamples = (int)target;

  /* Supply the original lookahead padding only if more output is necessary.
     The constant-parameter duration counter never includes this padding. */
  if (stream->numOutputSamples < expectedOutputSamples ||
      (isSpectrogramStream(stream) && remainingSamples > 0)) {
    if (!enlargeInputBufferIfNeeded(stream, 2 * maxRequired)) return 0;
    memset(stream->inputBuffer + remainingSamples * stream->numChannels, 0,
           2 * maxRequired * sizeof(sonicSample) * stream->numChannels);
    updateNumInputSamples(stream, 2 * maxRequired);
    stream->flushing = 1;
    stream->flushLimit = expectedOutputSamples;
    if (!sonicWriteFloatToStream(stream, NULL, 0)) {
      stream->flushing = 0;
      return 0;
    }
    stream->flushing = 0;
  }
  /* Do not expose samples beyond the rounded target, or manufacture samples
     after DSP if a target was not reached. */
  if (stream->numOutputSamples > expectedOutputSamples) {
    stream->numOutputSamples = expectedOutputSamples;
  }
  if (fixedDuration && stream->numOutputSamples < expectedOutputSamples) {
    stream->numOutputSamples = originalOutput;
    stream->processingFailed = 1;
    return 0;
  }
reset:
  /* Empty input and pitch buffers */
  stream->numInputSamples = 0;
  stream->inputPlayTime = 0.0f;
  stream->timeError = 0.0f;
  stream->numPitchSamples = 0;
  stream->pitchHistory = 0;
  stream->ratePhase = 0;
  stream->overlapMode = 0;
  stream->overlapRemainder = 0.5;
  stream->durationInputFrames = 0;
  stream->durationReadFrames = 0;
  stream->durationPrefix = 0;
  stream->durationVariable = 0;
  stream->flushing = 0;
  stream->flushLimit = 0;
  return 1;
}

/* Return the number of samples in the output buffer */
int sonicSamplesAvailable(sonicStream stream) {
  return stream != NULL ? availableOutput(stream) : 0;
}

/* If skip is greater than one, average skip samples together and write them to
   the down-sample buffer.  If numChannels is greater than one, mix the channels
   together as we down sample. */
static void downSampleInput(sonicStream stream, sonicSample* samples, int skip) {
  int numSamples = stream->maxRequired / skip;
  int samplesPerValue = stream->numChannels * skip;
  int i, j;
  double value;
  sonicSample* downSamples = stream->downSampleBuffer;

  for (i = 0; i < numSamples; i++) {
    value = 0;
    for (j = 0; j < samplesPerValue; j++) {
      value += *samples++;
    }
    value /= samplesPerValue;
    *downSamples++ = value;
  }
}

/* Find the best frequency match in the range using average magnitude
   difference. Accumulate in double even with float sample storage. */
static int findPitchPeriodInRange(const sonicSample* samples, int minPeriod,
                                  int maxPeriod, double* retMinDiff,
                                  double* retMaxDiff) {
  int period, bestPeriod = minPeriod;
  double minDiff = 0.0, maxDiff = 0.0;
  int i;

  for (period = minPeriod; period <= maxPeriod; period++) {
    double diff = 0.0;
    for (i = 0; i < period; i++) {
      diff += fabs((double)samples[i] - (double)samples[i + period]);
    }
    diff /= period;
    if (period == minPeriod || diff < minDiff) {
      minDiff = diff;
      bestPeriod = period;
    }
    if (diff > maxDiff) maxDiff = diff;
  }
  *retMinDiff = minDiff;
  *retMaxDiff = maxDiff;
  return bestPeriod;
}

/* At abrupt ends of voiced words, we can have pitch periods that are better
   approximated by the previous pitch period estimate.  Try to detect this case.
 */
static int prevPeriodBetter(sonicStream stream, double minDiff, double maxDiff,
                            int preferNewPeriod) {
  if (minDiff == 0 || stream->prevPeriod == 0) {
    return 0;
  }
  if (preferNewPeriod) {
    if (maxDiff > minDiff * 3) {
      /* Got a reasonable match this period */
      return 0;
    }
    if (minDiff * 2 <= stream->prevMinDiff * 3) {
      /* Mismatch is not that much greater this period */
      return 0;
    }
  } else {
    if (minDiff <= stream->prevMinDiff) {
      return 0;
    }
  }
  return 1;
}

/* Find the pitch period.  This is a critical step, and we may have to try
   multiple ways to get a good answer.  This version uses Average Magnitude
   Difference Function (AMDF).  To improve speed, we down sample by an integer
   factor get in the 11KHz range, and then do it again with a narrower
   frequency range without down sampling */
static int findPitchPeriod(sonicStream stream, sonicSample* samples,
                           int preferNewPeriod) {
  int minPeriod = stream->minPeriod;
  int maxPeriod = stream->maxPeriod;
  double minDiff, maxDiff;
  int retPeriod;
  int skip = computeSkip(stream, stream->sampleRate);
  int period;

  if (stream->numChannels == 1 && skip == 1) {
    period = findPitchPeriodInRange(samples, minPeriod, maxPeriod, &minDiff,
                                    &maxDiff);
  } else {
    downSampleInput(stream, samples, skip);
    period = findPitchPeriodInRange(stream->downSampleBuffer, minPeriod / skip,
                                    maxPeriod / skip, &minDiff, &maxDiff);
    if (skip != 1) {
      period *= skip;
      minPeriod = period - (skip << 2);
      maxPeriod = period + (skip << 2);
      if (minPeriod < stream->minPeriod) {
        minPeriod = stream->minPeriod;
      }
      if (maxPeriod > stream->maxPeriod) {
        maxPeriod = stream->maxPeriod;
      }
      if (stream->numChannels == 1) {
        period = findPitchPeriodInRange(samples, minPeriod, maxPeriod, &minDiff,
                                        &maxDiff);
      } else {
        downSampleInput(stream, samples, 1);
        period = findPitchPeriodInRange(stream->downSampleBuffer, minPeriod,
                                        maxPeriod, &minDiff, &maxDiff);
      }
    }
  }
  if (prevPeriodBetter(stream, minDiff, maxDiff, preferNewPeriod)) {
    retPeriod = stream->prevPeriod;
  } else {
    retPeriod = period;
  }
  stream->prevMinDiff = minDiff;
  stream->prevPeriod = period;
  return retPeriod;
}

/* Overlap two sound segments, ramp the volume of one down, while ramping the
   other one from zero up, and add them, storing the result at the output. */
static void overlapAdd(int numSamples, int numChannels, sonicSample* out,
                       sonicSample* rampDown, sonicSample* rampUp) {
  sonicSample* o;
  sonicSample* u;
  sonicSample* d;
  int i, t;

  for (i = 0; i < numChannels; i++) {
    o = out + i;
    u = rampUp + i;
    d = rampDown + i;
    for (t = 0; t < numSamples; t++) {
#ifdef SONIC_USE_SIN
      double ratio = sin(t * 3.14159265358979323846 / (2 * numSamples));
#else
      double ratio = (double)t / numSamples;
#endif
      *o = (sonicSample)((double)*d * (1.0 - ratio) + (double)*u * ratio);
      if (t + 1 < numSamples) {
        o += numChannels;
        d += numChannels;
        u += numChannels;
      }
    }
  }
}

/* Just move the new samples in the output buffer to the pitch buffer */
static int moveNewSamplesToPitchBuffer(sonicStream stream,
                                       int originalNumOutputSamples) {
  int numSamples = stream->numOutputSamples - originalNumOutputSamples;
  int numChannels = stream->numChannels;
  if (!enlargeBuffer(&stream->pitchBuffer, &stream->pitchBufferSize,
                     stream->numPitchSamples, numSamples, numChannels)) return 0;
  memcpy(stream->pitchBuffer + stream->numPitchSamples * numChannels,
         stream->outputBuffer + originalNumOutputSamples * numChannels,
         numSamples * sizeof(sonicSample) * numChannels);
  stream->numOutputSamples = originalNumOutputSamples;
  stream->numPitchSamples += numSamples;
  return 1;
}

/* Remove processed samples from the pitch buffer. */
static void removePitchSamples(sonicStream stream, int numSamples) {
  int numChannels = stream->numChannels;
  sonicSample* source = stream->pitchBuffer + numSamples * numChannels;

  if (numSamples == 0) {
    return;
  }
  if (numSamples != stream->numPitchSamples) {
    memmove(
        stream->pitchBuffer, source,
        (stream->numPitchSamples - numSamples) * sizeof(sonicSample) * numChannels);
  }
  stream->numPitchSamples -= numSamples;
}

/* Resampling phase in input frames. 48 fractional bits allow precise
   rate*pitch for the entire supported range, independent of sample rate.
   The 12-tap Hann-windowed sinc kernel and table remain unchanged. */
#define RATE_PHASE_ONE (UINT64_C(1) << 48)
#define RATE_PHASE_MASK (RATE_PHASE_ONE - 1)

static sonicSample interpolate(const sonicSample* in, int channels,
                               int phaseIndex, double fraction) {
  int lobePoints = (SINC_TABLE_SIZE - 1) / SINC_FILTER_POINTS;
  int i;
  double total = 0.0;
  for (i = 0; i < SINC_FILTER_POINTS; i++) {
    int left = i * lobePoints + phaseIndex;
    double weight = sincTable[left];
    /* An exact grid point at phase 0 can select the final table entry.
       Do not read the nonexistent right neighbour in that case. */
    if (fraction != 0.0) weight += (sincTable[left + 1] - weight) * fraction;
    total += (double)in[i * channels] * weight;
  }
  return (sonicSample)total;
}

/* Change rate without integer sample-rate truncation or cycle drift. */
static int adjustRate(sonicStream stream, double rate,
                      int originalNumOutputSamples) {
  int numChannels = stream->numChannels;
  int position, i;
  int lobePoints = (SINC_TABLE_SIZE - 1) / SINC_FILTER_POINTS;
  double scaledStep = rate * (double)RATE_PHASE_ONE;
  uint64_t step;
  sonicSample *in, *out;
  /* Guard the integer conversion and phase addition before using them. */
  if (!(scaledStep >= 1.0 && scaledStep < (double)(UINT64_MAX - RATE_PHASE_ONE))) return 0;
  step = (uint64_t)(scaledStep + 0.5);
  if (stream->numOutputSamples == originalNumOutputSamples && !stream->flushing) return 1;
  if (!moveNewSamplesToPitchBuffer(stream, originalNumOutputSamples)) return 0;
  if (stream->flushing) {
    /* Time stretching can compress the flush padding to fewer than 12
       frames. Provide FIR lookahead directly in the resampler domain. */
    if (!enlargeBuffer(&stream->pitchBuffer, &stream->pitchBufferSize,
                       stream->numPitchSamples, SINC_FILTER_POINTS, numChannels)) return 0;
    memset(stream->pitchBuffer + stream->numPitchSamples * numChannels, 0,
           (size_t)SINC_FILTER_POINTS * numChannels * sizeof(sonicSample));
    stream->numPitchSamples += SINC_FILTER_POINTS;
  }
  for (position = 0; position < stream->numPitchSamples - SINC_FILTER_POINTS; position++) {
    while (stream->ratePhase < RATE_PHASE_ONE) {
      uint64_t grid = (RATE_PHASE_ONE - stream->ratePhase) * (uint64_t)lobePoints;
      int phaseIndex = (int)(grid >> 48);
      double fraction = (double)(grid & RATE_PHASE_MASK) / (double)RATE_PHASE_ONE;
      if (stream->flushing && stream->numOutputSamples >= stream->flushLimit) return 1;
      if (!enlargeOutputBufferIfNeeded(stream, 1)) return 0;
      out = stream->outputBuffer + stream->numOutputSamples * numChannels;
      in = stream->pitchBuffer + position * numChannels;
      for (i = 0; i < numChannels; i++) {
        *out++ = interpolate(in++, numChannels, phaseIndex, fraction);
      }
      stream->ratePhase += step;
      stream->numOutputSamples++;
    }
    stream->ratePhase -= RATE_PHASE_ONE;
  }
  removePitchSamples(stream, position);
  return 1;
}

/* Improved Hann-sinc: a 64-input-frame base support, widening with
   decimation. For downsampling use a 10% guard band below the target
   Nyquist; interpolation uses the source Nyquist. Accumulate in double,
   normalize by the full kernel sum (including zero extension at edges).
   The sin/cos recurrence avoids two transcendental evaluations per tap.
   No coefficient table, PCM scaling, per-kernel allocation or mutable
   global state. The existing pitch buffer retains the required history. */
#define HANN_RADIUS 32.0
#define HANN_PI 3.14159265358979323846264338327950288

static void hannInterpolate(sonicStream stream, int position, double fraction,
                            double radius, double cutoff, double sincSin,
                            double sincCos, double winSin, double winCos,
                            sonicSample *out) {
  int channels = stream->numChannels;
  int i, j;
  int first = (int)ceil(fraction - radius);
  int last = (int)floor(fraction + radius);
  double x = first - fraction;
  double z = HANN_PI * cutoff * x;
  double sn = sin(z), cs = cos(z);
  double wn = sin(HANN_PI * x / radius), wc = cos(HANN_PI * x / radius);
  double sum = 0.0, accum[SONIC_MAX_CHANNELS];
  for (j = 0; j < channels; ++j) accum[j] = 0.0;
  for (i = first; i <= last; ++i) {
    double arg = HANN_PI * cutoff * (i - fraction);
    double weight = (fabs(arg) < 1e-8 ? 1.0 : sn / arg) * (0.5 + 0.5 * wc);
    double nextSn = sn * sincCos + cs * sincSin;
    double nextWn = wn * winCos + wc * winSin;
    sum += weight;
    if (i >= -position && i < stream->numPitchSamples - position) {
      const sonicSample *in = stream->pitchBuffer + (position + i) * channels;
      for (j = 0; j < channels; ++j) accum[j] += (double)in[j] * weight;
    }
    cs = cs * sincCos - sn * sincSin;
    sn = nextSn;
    wc = wc * winCos - wn * winSin;
    wn = nextWn;
  }
  for (j = 0; j < channels; ++j) out[j] = (sonicSample)(accum[j] / sum);
}

/* The logical cursor starts at the first real input frame, not the center
   of a forward-only buffer. History is excluded from pending duration.
   While streaming, only evaluate a frame after its future support exists.
   On flush, samples outside the available buffer are implicitly zero. */
static int adjustRateHann(sonicStream stream, double rate,
                          int originalNumOutputSamples) {
  double scale = rate > 1.0 ? rate : 1.0;
  double radius = HANN_RADIUS * scale;
  double cutoff = rate > 1.0 ? 0.90 / rate : 1.0;
  double scaledStep = rate * (double)RATE_PHASE_ONE;
  double sincSin = sin(HANN_PI * cutoff), sincCos = cos(HANN_PI * cutoff);
  double winSin = sin(HANN_PI / radius), winCos = cos(HANN_PI / radius);
  int half = (int)ceil(radius);
  int position, end, keep;
  int channels = stream->numChannels;
  uint64_t step;

  if (!(scaledStep >= 1.0 && scaledStep < (double)(UINT64_MAX - RATE_PHASE_ONE))) return 0;
  step = (uint64_t)(scaledStep + 0.5);
  if (!moveNewSamplesToPitchBuffer(stream, originalNumOutputSamples)) return 0;
  end = stream->numPitchSamples - (stream->flushing ? 0 : half);

  for (position = stream->pitchHistory; position < end; ++position) {
    while (stream->ratePhase < RATE_PHASE_ONE) {
      double fraction = (double)stream->ratePhase / (double)RATE_PHASE_ONE;
      sonicSample *out;
      if (stream->flushing && stream->numOutputSamples >= stream->flushLimit) return 1;
      if (!enlargeOutputBufferIfNeeded(stream, 1)) return 0;
      out = stream->outputBuffer + stream->numOutputSamples * channels;
      hannInterpolate(stream, position, fraction, radius, cutoff,
                      sincSin, sincCos, winSin, winCos, out);
      stream->ratePhase += step;
      stream->numOutputSamples++;
    }
    stream->ratePhase -= RATE_PHASE_ONE;
  }
  /* A ratio change may request more history than previously retained.
     Missing past samples are zero-extended. Smooth dynamic transitions
     (including phase continuity) are deliberately a separate task. */
  keep = position < half ? position : half;
  removePitchSamples(stream, position - keep);
  stream->pitchHistory = keep;
  return 1;
}

/* Skip over a pitch period.  Return the number of output samples. */
static int skipPitchPeriod(sonicStream stream, sonicSample* samples, double speed,
                           int period) {
  int newSamples;
  int numChannels = stream->numChannels;

  if (speed >= 2.0f) {
    /* For speeds >= 2.0, we skip over a portion of each pitch period rather
       than dropping whole pitch periods. */
    double ideal = period / (speed - 1.0) + stream->overlapRemainder;
    newSamples = (int)ideal;
    stream->overlapRemainder = ideal - newSamples;
  } else {
    newSamples = period;
  }
  /* At very high speed, consuming a period with no overlap is valid. */
  if (newSamples == 0) return 0;
  if (!enlargeOutputBufferIfNeeded(stream, newSamples)) return -1;
  overlapAdd(newSamples, numChannels,
             stream->outputBuffer + stream->numOutputSamples * numChannels,
             samples, samples + period * numChannels);
  stream->numOutputSamples += newSamples;
  return newSamples;
}

/* Insert a pitch period, and determine how much input to copy directly. */
static int insertPitchPeriod(sonicStream stream, sonicSample* samples, double speed,
                             int period) {
  int newSamples, repetitions = 1, total, j;
  sonicSample* out;
  int numChannels = stream->numChannels;
  if (speed <= 0.5) {
    double ideal = period * speed / (1.0 - speed);
    double accumulated = ideal + stream->overlapRemainder;
    if (!(ideal > 0.0)) return -1;
    if (accumulated < 1.0) {
      /* Group zero-progress insertions into a single bounded operation:
         repeat the period until one input frame can be consumed. */
      double needed = ceil((1.0 - stream->overlapRemainder) / ideal);
      if (!(needed >= 1.0 && needed < INT_MAX)) return -1;
      repetitions = (int)needed;
      accumulated = ideal * repetitions + stream->overlapRemainder;
      if (accumulated < 1.0) {
        repetitions++;
        accumulated += ideal;
      }
    }
    if (!(accumulated >= 1.0 && accumulated < (double)period + 1.0)) return -1;
    newSamples = (int)accumulated;
    stream->overlapRemainder = accumulated - newSamples;
  } else {
    newSamples = period;
  }
  if (repetitions > (frameLimit(numChannels) - newSamples) / period) return -1;
  total = repetitions * period + newSamples;
  if (!enlargeOutputBufferIfNeeded(stream, total)) return -1;
  out = stream->outputBuffer + stream->numOutputSamples * numChannels;
  for (j = 0; j < repetitions; j++) {
    memcpy(out, samples, (size_t)period * numChannels * sizeof(sonicSample));
    out += period * numChannels;
  }
  overlapAdd(newSamples, numChannels, out, samples + period * numChannels, samples);
  stream->numOutputSamples += total;
  return newSamples;
}

/* PICOLA copies input to output until the total output samples == consumed
   input samples * speed. */
static int copyUnmodifiedSamples(sonicStream stream, sonicSample* samples,
                                 double speed, int position, int* newSamples) {
  int availableSamples = stream->numInputSamples - position;
  double inputToCopyFloat =
      1 - stream->timeError * speed / (stream->samplePeriod * (speed - 1.0));

  if (!(inputToCopyFloat >= 1.0f)) return 0;
  *newSamples = (double)inputToCopyFloat >= availableSamples ? availableSamples
                                                             : (int)inputToCopyFloat;
  if (!copyToOutput(stream, samples, *newSamples)) {
    return 0;
  }
  stream->timeError +=
      *newSamples * stream->samplePeriod * (speed - 1.0) / speed;
  return 1;
}

/* Resample as many pitch periods as we have buffered on the input.  Return 0 if
   we fail to resize an input or output buffer. */
static int changeSpeed(sonicStream stream, double speed, int outputLimit) {
  sonicSample* samples;
  int numSamples = stream->numInputSamples;
  int position = 0, period, newSamples;
  int maxRequired = stream->maxRequired;
  int mode = speed >= 2.0 ? 1 : (speed <= 0.5 ? -1 : 0);
  if (mode != stream->overlapMode) {
    stream->overlapMode = mode;
    /* For very high speed, start with a ceiling bias so an initial short
       segment is not discarded entirely before its first output frame. */
    stream->overlapRemainder = mode == 1 ? 1.0 - 1e-8 : 0.5;
    stream->timeError = 0.0;
  }

  if (stream->numInputSamples < maxRequired || stream->numOutputSamples >= outputLimit) {
    return 1;
  }
  do {
    samples = stream->inputBuffer + position * stream->numChannels;
    if ((speed > 1.0f && speed < 2.0f && stream->timeError < 0.0f) ||
        (speed < 1.0f && speed > 0.5f && stream->timeError > 0.0f)) {
      /* Deal with the case where PICOLA is still copying input samples to
         output unmodified, */
      if (!copyUnmodifiedSamples(stream, samples, speed, position,
                                 &newSamples)) {
        return 0;
      }
      position += newSamples;
    } else {
      /* We are in the remaining cases, either inserting/removing a pitch period
         for speed < 2.0X, or a portion of one for speed >= 2.0X. */
      period = findPitchPeriod(stream, samples, 1);
#ifdef SONIC_SPECTROGRAM
      if (stream->spectrogram != NULL) {
        sonicAddNativePitchPeriodToSpectrogram(stream->spectrogram, samples, period,
                                         stream->numChannels);
        newSamples = period;
        position += period;
      } else
#endif /* SONIC_SPECTROGRAM */
        if (speed > 1.0) {
          newSamples = skipPitchPeriod(stream, samples, speed, period);
          if (newSamples < 0) return 0;
          position += period + newSamples;
          if (speed < 2.0) {
            stream->timeError += newSamples * stream->samplePeriod -
                                 (period + newSamples) * stream->inputPlayTime /
                                     stream->numInputSamples;
          }
        } else {
          newSamples = insertPitchPeriod(stream, samples, speed, period);
          if (newSamples <= 0) return 0;
          position += newSamples;
          if (speed > 0.5) {
            stream->timeError +=
                (period + newSamples) * stream->samplePeriod -
                newSamples * stream->inputPlayTime / stream->numInputSamples;
          }
        }
    }
  } while (position <= numSamples - maxRequired && stream->numOutputSamples < outputLimit);
  removeInputSamples(stream, position);
  return 1;
}

/* Resample as many pitch periods as we have buffered on the input.  Return 0 if
   we fail to resize an input or output buffer.  Also scale the output by the
   volume. */
static int processStreamInput(sonicStream stream) {
  int originalNumOutputSamples = stream->numOutputSamples;
  double rate = (double)stream->rate * stream->pitch;
  double localSpeed;
  int outputLimit = frameLimit(stream->numChannels);

  if (stream->numInputSamples == 0) {
    return 1;
  }
  localSpeed = fixedDurationActive(stream) ?
      (double)stream->speed / stream->pitch :
      stream->numInputSamples * stream->samplePeriod / stream->inputPlayTime;
  if (!(localSpeed > 0.0f && localSpeed <= FLT_MAX)) goto failed;
  if (stream->flushing && !isSpectrogramStream(stream)) {
    double needed = stream->flushLimit - originalNumOutputSamples;
    if (rate != 1.0 || stream->numPitchSamples != 0) {
      needed = ceil(needed * rate + (double)stream->ratePhase / (double)RATE_PHASE_ONE) +
               (stream->resamplerMode == SONIC_RESAMPLER_HANN ? 0 : SINC_FILTER_POINTS) -
               (stream->numPitchSamples - stream->pitchHistory);
    }
    if (needed < 0.0) needed = 0.0;
    if (needed < outputLimit - originalNumOutputSamples) {
      outputLimit = originalNumOutputSamples + (int)needed;
    }
  }
  if (localSpeed > 1.00001 || localSpeed < 0.99999) {
    if (!changeSpeed(stream, localSpeed, outputLimit)) goto failed;
  } else {
    if (!copyInputToOutput(stream, stream->numInputSamples)) goto failed;
  }
  /* If a resampled segment still has pending pitch samples, keep them in
     order even when the effective rate changes back to unity. This retains
     the FIR path until flush/reset rather than stranding the old queue. */
  if (rate != 1.0f || stream->numPitchSamples != 0) {
    if (stream->resamplerMode == SONIC_RESAMPLER_HANN) {
      if (!adjustRateHann(stream, rate, originalNumOutputSamples)) goto failed;
    } else if (!adjustRate(stream, rate, originalNumOutputSamples)) goto failed;
  }
  if (stream->volume != 1.0f) {
    /* Adjust output volume. */
    scaleSamples(
        stream->outputBuffer + originalNumOutputSamples * stream->numChannels,
        (stream->numOutputSamples - originalNumOutputSamples) *
            stream->numChannels,
        stream->volume);
  }
  return 1;

failed:
  /* No partially processed output is exposed. Previously queued output is
     still readable; reset before trying to process any more input. */
  stream->numOutputSamples = originalNumOutputSamples;
  stream->processingFailed = 1;
  return 0;
}

static int processAcceptedInput(sonicStream stream, int numSamples) {
  if (numSamples > 0) {
    if (stream->durationInputFrames == 0) stream->durationPrefix = stream->numOutputSamples;
    if ((uint64_t)numSamples > UINT64_MAX - stream->durationInputFrames) {
      stream->durationVariable = 1;
    } else {
      stream->durationInputFrames += (uint64_t)numSamples;
    }
  }
  return processStreamInput(stream);
}

static int validInputBlock(sonicStream stream, const void* samples, int numSamples,
                           size_t sampleSize) {
  return stream != NULL && !stream->processingFailed && numSamples >= 0 &&
         numSamples <= frameLimit(stream->numChannels) &&
         (size_t)numSamples <= (size_t)PTRDIFF_MAX / sampleSize / stream->numChannels &&
         (numSamples == 0 || samples != NULL);
}

/* Write floating point data to the input buffer and process it. */
int sonicWriteFloatToStream(sonicStream stream, const float* samples,
                            int numSamples) {
  if (!validInputBlock(stream, samples, numSamples, sizeof(*samples)) ||
      !addFloatSamplesToInputBuffer(stream, samples, numSamples)) {
    return 0;
  }
  return processAcceptedInput(stream, numSamples);
}

/* Write double data to the input buffer and process it. */
int sonicWriteDoubleToStream(sonicStream stream, const double* samples,
                             int numSamples) {
  if (!validInputBlock(stream, samples, numSamples, sizeof(*samples)) ||
      !addDoubleSamplesToInputBuffer(stream, samples, numSamples)) {
    return 0;
  }
  return processAcceptedInput(stream, numSamples);
}

/* Write signed 16-bit PCM through the explicit integer API. */
int sonicWriteShortToStream(sonicStream stream, const short* samples,
                            int numSamples) {
  if (!validInputBlock(stream, samples, numSamples, sizeof(*samples)) ||
      !addShortSamplesToInputBuffer(stream, samples, numSamples)) {
    return 0;
  }
  return processAcceptedInput(stream, numSamples);
}

/* Simple wrapper around sonicWriteFloatToStream that does the unsigned char to
   float conversion for you. */
int sonicWriteUnsignedCharToStream(sonicStream stream,
                                   const unsigned char* samples,
                                   int numSamples) {
  if (!validInputBlock(stream, samples, numSamples, sizeof(*samples)) ||
      !addUnsignedCharSamplesToInputBuffer(stream, samples, numSamples)) {
    return 0;
  }
  return processAcceptedInput(stream, numSamples);
}

/* Create a configured temporary stream for the one-shot interfaces. */
static sonicStream createConfiguredStream(int sampleRate, int numChannels,
                                          float speed, float pitch, float rate,
                                          float volume) {
  sonicStream stream = sonicCreateStream(sampleRate, numChannels);
  if (stream != NULL) {
    sonicSetSpeed(stream, speed);
    sonicSetPitch(stream, pitch);
    sonicSetRate(stream, rate);
    sonicSetVolume(stream, volume);
  }
  return stream;
}

/* Legacy in-place APIs: the caller remains responsible for output capacity. */
int sonicChangeFloatSpeed(float* samples, int numSamples, float speed,
                          float pitch, float rate, float volume,
                          int useChordPitch, int sampleRate, int numChannels) {
  sonicStream stream;
  if (samples == NULL || numSamples <= 0) return 0;
  stream = createConfiguredStream(sampleRate, numChannels, speed, pitch, rate, volume);
  if (stream == NULL) return 0;
  if (!sonicWriteFloatToStream(stream, samples, numSamples) || !sonicFlushStream(stream)) {
    sonicDestroyStream(stream);
    return 0;
  }
  numSamples = sonicReadFloatFromStream(stream, samples, sonicSamplesAvailable(stream));
  sonicDestroyStream(stream);
  return numSamples;
}

int sonicChangeShortSpeed(short* samples, int numSamples, float speed,
                          float pitch, float rate, float volume,
                          int useChordPitch, int sampleRate, int numChannels) {
  sonicStream stream;
  if (samples == NULL || numSamples <= 0) return 0;
  stream = createConfiguredStream(sampleRate, numChannels, speed, pitch, rate, volume);
  if (stream == NULL) return 0;
  if (!sonicWriteShortToStream(stream, samples, numSamples) || !sonicFlushStream(stream)) {
    sonicDestroyStream(stream);
    return 0;
  }
  numSamples = sonicReadShortFromStream(stream, samples, sonicSamplesAvailable(stream));
  sonicDestroyStream(stream);
  return numSamples;
}

/* Check actual output length before writing to the caller's buffer. */
int sonicChangeDoubleSpeed(double* samples, int numSamples, int capacitySamples,
                           float speed, float pitch, float rate, float volume,
                           int useChordPitch, int sampleRate, int numChannels) {
  sonicStream stream;
  int result;
  if (samples == NULL || numSamples <= 0 || capacitySamples < numSamples) return 0;
  stream = createConfiguredStream(sampleRate, numChannels, speed, pitch, rate, volume);
  if (stream == NULL) return 0;
  if (!sonicWriteDoubleToStream(stream, samples, numSamples) || !sonicFlushStream(stream)) {
    sonicDestroyStream(stream);
    return 0;
  }
  result = sonicSamplesAvailable(stream);
  if (result > capacitySamples) {
    sonicDestroyStream(stream);
    return 0;
  }
  result = sonicReadDoubleFromStream(stream, samples, result);
  sonicDestroyStream(stream);
  return result;
}
