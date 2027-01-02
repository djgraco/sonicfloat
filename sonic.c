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
#define RATE_PHASE_ONE (UINT64_C(1) << 48)
#define RATE_PHASE_MASK (RATE_PHASE_ONE - 1)
#define HANN_RADIUS 32.0
#define HQ_RADIUS 192.0

/* The exact fast paths rely on double expressions being evaluated as
   double. Keep the original scalar path on excess-precision or unknown
   targets (e.g. some x87 configurations), and never enable fast-math. */
#if !defined(SONIC_REFERENCE_DSP) && !defined(__FAST_MATH__) && !defined(_M_FP_FAST) && \
    ((defined(FLT_EVAL_METHOD) && FLT_EVAL_METHOD == 0) || \
     (defined(__FLT_EVAL_METHOD__) && __FLT_EVAL_METHOD__ == 0))
#define SONIC_EXACT_DSP 1
#else
#define SONIC_EXACT_DSP 0
#endif
#if SONIC_EXACT_DSP && !defined(SONIC_NO_MALLOC)
#define SONIC_EXACT_FIR_CACHE 1
#else
#define SONIC_EXACT_FIR_CACHE 0
#endif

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
  double stretchFrameError; /* Generated minus requested pre-FIR frames. */
  int processingFailed; /* Reset required after incomplete DSP processing. */
  uint64_t ratePhase; /* Q16.48 phase relative to the current input frame. */
  double overlapRemainder; /* Fractional overlap frames, carried across writes. */
  int overlapMode; /* -1 slow outer regime, 1 fast outer regime, 0 ordinary. */
  uint64_t durationInputFrames; /* Actual input, never synthetic flush padding. */
  uint64_t durationReadFrames;  /* Real frames read from the current segment. */
  double durationExpected; /* Sum of per-write requested output frames. */
  double durationCompensation; /* Kahan summation compensation. */
  double durationRate; /* Effective resampling ratio of first real write. */
  int durationRateChanged; /* A different FIR clock was applied in this segment. */
  int durationPrefix; /* Already finalized frames from an earlier segment. */
  int durationVariable; /* Changed speed, pitch or rate since segment start. */
  int flushing;
  int tailSourceFrames; /* Real source count for audio-only terminal extension. */
  int tailSourcePeriod; /* Reuse this many real frames at the endpoint. */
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
  int resamplerHistoryFrames; /* Optional minimum retained past support. */
  int resamplerSmoothingFrames; /* Opt-in cutoff release, in output frames. */
  int smoothingRemaining;
  double smoothingCutoff, smoothingFrom, smoothingTarget;
  int centeredActive; /* Stay on the FIR path until segment end, including unity. */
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
      (mode != SONIC_RESAMPLER_LEGACY && mode != SONIC_RESAMPLER_HANN &&
       mode != SONIC_RESAMPLER_HQ)) return 0;
  if (stream->resamplerMode == mode) return 1;
  if (stream->durationInputFrames != 0 || stream->numInputSamples != 0 ||
      stream->numPitchSamples != 0 || stream->flushing) return 0;
  stream->resamplerMode = mode;
  return 1;
}

/* An opt-in history reserve avoids retaining the worst-case filter span
   for every fixed-ratio stream. The setting is a number of frames, not bytes. */
int sonicGetResamplerHistoryFrames(sonicStream stream) {
  return stream != NULL ? stream->resamplerHistoryFrames : 0;
}

int sonicSetResamplerHistoryFrames(sonicStream stream, int frames) {
  if (stream == NULL || stream->processingFailed || frames < 0 ||
      frames > SONIC_MAX_RESAMPLER_HISTORY_FRAMES) return 0;
  if (stream->resamplerHistoryFrames == frames) return 1;
  if (stream->durationInputFrames != 0 || stream->numInputSamples != 0 ||
      stream->numPitchSamples != 0 || stream->flushing) return 0;
  stream->resamplerHistoryFrames = frames;
  return 1;
}

/* Only bandwidth release is smoothed: closing the anti-alias filter must
   remain immediate. Change this setting only at segment boundaries. */
int sonicGetResamplerSmoothingFrames(sonicStream stream) {
  return stream != NULL ? stream->resamplerSmoothingFrames : 0;
}

int sonicSetResamplerSmoothingFrames(sonicStream stream, int frames) {
  if (stream == NULL || stream->processingFailed || frames < 0 ||
      frames > SONIC_MAX_RESAMPLER_SMOOTHING_FRAMES) return 0;
  if (stream->resamplerSmoothingFrames == frames) return 1;
  if (stream->durationInputFrames != 0 || stream->numInputSamples != 0 ||
      stream->numPitchSamples != 0 || stream->flushing) return 0;
  stream->resamplerSmoothingFrames = frames;
  return 1;
}

static void clearResamplerSmoothing(sonicStream stream) {
  stream->smoothingRemaining = 0;
  stream->smoothingCutoff = stream->smoothingFrom = stream->smoothingTarget = 0.0;
}

/* Called only when an output center is actually emitted. This avoids
   restarting or advancing a transition on a setter or a short write with
   no output. Retarget from the last emitted cutoff, not the old target. */
static double releasedResamplerCutoff(sonicStream stream, double target) {
  if (target != stream->smoothingTarget) {
    stream->smoothingTarget = target;
    if (stream->smoothingCutoff == 0.0 || target <= stream->smoothingCutoff) {
      stream->smoothingCutoff = target;
      stream->smoothingRemaining = 0;
    } else {
      stream->smoothingFrom = stream->smoothingCutoff;
      stream->smoothingRemaining = stream->resamplerSmoothingFrames;
    }
  }
  if (stream->smoothingRemaining > 0) {
    double t;
    --stream->smoothingRemaining;
    if (stream->smoothingRemaining == 0) stream->smoothingCutoff = target;
    else {
      t = 1.0 - (double)stream->smoothingRemaining / stream->resamplerSmoothingFrames;
      stream->smoothingCutoff = stream->smoothingFrom +
          (target - stream->smoothingFrom) * t * t * (3.0 - 2.0 * t);
    }
  }
  return stream->smoothingCutoff;
}

static int resamplerNeeded(sonicStream stream, double rate) {
  return rate != 1.0 || stream->numPitchSamples > stream->pitchHistory ||
         stream->centeredActive;
}

int sonicGetResamplerLookahead(sonicStream stream) {
  double rate, scale;
  if (stream == NULL) return 0;
  rate = (double)stream->rate * stream->pitch;
  if (!resamplerNeeded(stream, rate)) return 0;
  if (stream->resamplerMode == SONIC_RESAMPLER_LEGACY) return SINC_FILTER_POINTS;
  scale = rate > 1.0 ? rate : 1.0;
  return (int)ceil((stream->resamplerMode == SONIC_RESAMPLER_HQ ?
                    HQ_RADIUS : HANN_RADIUS) * scale);
}

int sonicGetPendingResamplerFrames(sonicStream stream) {
  return stream != NULL ? stream->numPitchSamples - stream->pitchHistory : 0;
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
  stream->centeredActive = 0;
  stream->remainingInputToCopy = 0;
  stream->inputPlayTime = 0.0f;
  stream->timeError = 0.0f;
  stream->stretchFrameError = 0.0;
  stream->ratePhase = 0;
  clearResamplerSmoothing(stream);
  stream->overlapMode = 0;
  stream->overlapRemainder = 0.5;
  stream->durationInputFrames = 0;
  stream->durationReadFrames = 0;
  stream->durationExpected = 0.0;
  stream->durationCompensation = 0.0;
  stream->durationRate = 0.0;
  stream->durationRateChanged = 0;
  stream->durationPrefix = 0;
  stream->durationVariable = 0;
  stream->flushing = 0;
  stream->tailSourceFrames = stream->tailSourcePeriod = 0;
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
  clearResamplerSmoothing(stream);
  stream->overlapMode = 0;
  stream->overlapRemainder = 0.5;
  stream->durationInputFrames = 0;
  stream->durationReadFrames = 0;
  stream->durationExpected = 0.0;
  stream->durationCompensation = 0.0;
  stream->durationRate = 0.0;
  stream->durationRateChanged = 0;
  stream->durationPrefix = 0;
  stream->durationVariable = 0;
  stream->flushing = 0;
  stream->tailSourceFrames = stream->tailSourcePeriod = 0;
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

/* A terminal audio operation may need another pitch period of support.
   Map only its audio source to a genuine frame of the final real period;
   the zero-extended AMDF analysis buffer is never an audio source. */
static int tailSourceIndex(sonicStream stream, int index) {
  int real = stream->tailSourceFrames, period = stream->tailSourcePeriod;
  if (index < real) return index;
  return real - period + (index - real) % period;
}

static void copyAudioFrames(sonicStream stream, sonicSample *out,
                            sonicSample *in, int frames) {
  int channels = stream->numChannels;
  if (stream->tailSourceFrames) {
    int i, start = (int)((in - stream->inputBuffer) / channels);
    if (start >= stream->tailSourceFrames || frames > stream->tailSourceFrames - start) {
      for (i = 0; i < frames; ++i) {
        memcpy(out + i * channels, stream->inputBuffer +
               tailSourceIndex(stream, start + i) * channels,
               (size_t)channels * sizeof(sonicSample));
      }
      return;
    }
  }
  memcpy(out, in, (size_t)frames * channels * sizeof(sonicSample));
}

/* Copy from samples to the output buffer */
static int copyToOutput(sonicStream stream, sonicSample* samples, int numSamples) {
  if (!enlargeOutputBufferIfNeeded(stream, numSamples)) {
    return 0;
  }
  copyAudioFrames(stream, stream->outputBuffer + stream->numOutputSamples * stream->numChannels,
                  samples, numSamples);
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

/* A constant FIR clock permits a rounded cumulative duration target even
   with variable stretch. A changed clock processes already queued input at
   the new ratio; summing per-write output durations would not describe that
   schedule. Preserve the fixed arithmetic for the existing fixed path. */
static int durationTargetActive(sonicStream stream) {
  return stream->durationInputFrames != 0 && !stream->durationRateChanged &&
         !isSpectrogramStream(stream);
}

static void observeDurationRate(sonicStream stream, double rate) {
  if (stream->durationInputFrames != 0 && rate != stream->durationRate)
    stream->durationRateChanged = 1;
}

/* Earlier flushed-but-unread frames are kept separately. */
static double remainingDuration(sonicStream stream) {
  double target = floor((fixedDurationActive(stream) ?
                         (double)stream->durationInputFrames /
                         ((double)stream->speed * stream->rate) :
                         stream->durationExpected) + 0.5);
  double remaining = target - (double)stream->durationReadFrames;
  if (remaining < 0.0) remaining = 0.0;
  return remaining + stream->durationPrefix;
}

static int availableOutput(sonicStream stream) {
  int available = stream->numOutputSamples;
  if (durationTargetActive(stream)) {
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
  if (stream->durationInputFrames != 0 && !isSpectrogramStream(stream)) {
    int fromPrefix = numSamples < stream->durationPrefix ? numSamples : stream->durationPrefix;
    stream->durationPrefix -= fromPrefix;
    if ((uint64_t)(numSamples - fromPrefix) > UINT64_MAX - stream->durationReadFrames) {
      stream->durationVariable = stream->durationRateChanged = 1;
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

/* Is phase + count*step at or beyond the real end of the pending buffer?
   Split the 48-bit fraction to avoid overflow and nonportable 128-bit math.
   count is bounded by the signed-int frame limit. */
static int cursorAtEnd(uint64_t phase, uint64_t step, int count, int pending) {
  const uint64_t mask24 = (UINT64_C(1) << 24) - 1;
  uint64_t a = (step & mask24) * (uint64_t)count;
  uint64_t b = ((step >> 24) & mask24) * (uint64_t)count + (a >> 24);
  uint64_t frac = ((b & mask24) << 24) | (a & mask24);
  uint64_t whole = (step >> 48) * (uint64_t)count + (b >> 24) +
                   (phase >> 48) + ((frac + (phase & RATE_PHASE_MASK)) >> 48);
  return whole >= (uint64_t)pending;
}

/* Number of scheduled sample centers strictly before the real end.
   A variable-rate segment cannot use the fixed-ratio duration formula. */
static int pendingRateOutput(sonicStream stream, double rate, int pending, int *count) {
  uint64_t step = (uint64_t)(rate * (double)RATE_PHASE_ONE + 0.5);
  int lo = 0, hi = frameLimit(stream->numChannels) - stream->numOutputSamples;
  if (!cursorAtEnd(stream->ratePhase, step, hi, pending)) return 0;
  while (lo < hi) {
    int mid = lo + (hi - lo) / 2;
    if (cursorAtEnd(stream->ratePhase, step, mid, pending)) hi = mid;
    else lo = mid + 1;
  }
  *count = lo;
  return 1;
}

/* Queue snapshot, not an end-to-end delay for arbitrary future writes.
   Return -1 when a changing FIR clock and unstretched input prevent an exact
   prediction, or the count cannot be represented in the audio buffer. */
int sonicGetRemainingOutputFrames(sonicStream stream) {
  double rate, target = -1.0;
  int count, physical;
  if (stream == NULL || stream->processingFailed || isSpectrogramStream(stream)) return -1;
  if (stream->durationInputFrames == 0) return stream->numOutputSamples;
  rate = (double)stream->rate * stream->pitch;
  if (durationTargetActive(stream) && rate == stream->durationRate)
    target = remainingDuration(stream);
  if (stream->numInputSamples != 0) {
    return target >= 0.0 && target <= frameLimit(stream->numChannels) ? (int)target : -1;
  }
  /* With no unstretched input, do not predict output
     beyond the actual pending FIR centers just to meet a duration target. */
  if (!pendingRateOutput(stream, rate, stream->numPitchSamples - stream->pitchHistory, &count))
    return -1;
  physical = stream->numOutputSamples + count;
  return target >= 0.0 && target < physical ? (int)target : physical;
}

int sonicGetPendingInputFrames(sonicStream stream) {
  return stream != NULL ? stream->numInputSamples : 0;
}

static double bufferedStretchSpeed(sonicStream stream) {
  if (stream->numInputSamples == 0 || !stream->durationVariable)
    return (double)stream->speed / stream->pitch;
  return stream->numInputSamples * stream->samplePeriod / stream->inputPlayTime;
}

int sonicGetTimeStretchLookahead(sonicStream stream) {
  double speed;
  if (stream == NULL) return 0;
  speed = bufferedStretchSpeed(stream);
  return speed > 1.00001 || speed < 0.99999 ? stream->maxRequired : 0;
}

static int adjustRate(sonicStream stream, double rate, int originalNumOutputSamples);
static int adjustRateCentered(sonicStream stream, double rate, int originalNumOutputSamples);
static int renderStretchTail(sonicStream stream, int frames);

/* Minimal additional pre-FIR frames required to reach a queue target.
   Use the same Q16.48 phase comparison as pendingRateOutput; no floating
   conversion of large phase/count products. */
static int requiredTailFrames(sonicStream stream, double rate, int count, int *frames) {
  int pending = stream->numPitchSamples - stream->pitchHistory;
  int lo = 0, hi = frameLimit(stream->numChannels) - stream->numPitchSamples;
  uint64_t step = (uint64_t)(rate * (double)RATE_PHASE_ONE + 0.5);
  if (count <= 0) { *frames = 0; return 1; }
  if (cursorAtEnd(stream->ratePhase, step, count - 1, pending + hi)) return 0;
  while (lo < hi) {
    int mid = lo + (hi - lo) / 2;
    if (cursorAtEnd(stream->ratePhase, step, count - 1, pending + mid)) lo = mid + 1;
    else hi = mid;
  }
  *frames = lo;
  return 1;
}

/* Force the sonic stream to generate output using whatever data it currently
   has.  No extra delay will be added to the output, but flushing in the middle
   of words could introduce distortion. */
int sonicFlushStream(sonicStream stream) {
  int maxRequired, remainingSamples, expectedOutputSamples, targetActive, originalOutput;
  int exactPending = 0, pendingCount;
  double speed, rate, target;
  if (stream == NULL || stream->processingFailed) return 0;
  maxRequired = stream->maxRequired;
  remainingSamples = stream->numInputSamples;
  originalOutput = stream->numOutputSamples;
  speed = isSpectrogramStream(stream) ?
          (double)stream->speed / stream->pitch : bufferedStretchSpeed(stream);
  rate = (double)stream->rate * stream->pitch;
  targetActive = durationTargetActive(stream) && rate == stream->durationRate;
  if (!targetActive && remainingSamples == 0 &&
      stream->numPitchSamples == stream->pitchHistory) goto reset;
  if (remainingSamples == 0 && !isSpectrogramStream(stream)) {
    if (!pendingRateOutput(stream, rate, stream->numPitchSamples - stream->pitchHistory, &pendingCount)) return 0;
    target = stream->numOutputSamples + pendingCount;
    if (targetActive && remainingDuration(stream) < target)
      target = remainingDuration(stream);
    exactPending = 1;
  } else if (targetActive) {
    target = remainingDuration(stream);
  } else if (stream->durationVariable && !isSpectrogramStream(stream)) {
    /* Use the actual queued stretch time, rather than relabeling it with
       the last setter. This is still an estimate of the stretch-domain
       tail, but its FIR sample centers are counted using the real phase. */
    double stretch = floor(stream->inputPlayTime / stream->samplePeriod + 0.5);
    int pending = stream->numPitchSamples - stream->pitchHistory;
    if (!(stretch >= 0.0 && stretch <= frameLimit(stream->numChannels) - pending))
      return 0;
    pending += (int)stretch;
    if (!pendingRateOutput(stream, rate, pending, &pendingCount)) return 0;
    target = stream->numOutputSamples + pendingCount;
  } else {
    target = stream->numOutputSamples +
             floor((remainingSamples / speed + stream->numPitchSamples -
                    stream->pitchHistory) / rate + 0.5);
  }
  if (!(target >= 0.0 && target <= frameLimit(stream->numChannels))) return 0;
  expectedOutputSamples = (int)target;

  /* Audio flush: render from the real buffered tail, using a real period
     for unavailable audio support, then independently drain the FIR's real
     centers. Zero extension is only analysis/FIR support, never stretch audio. */
  if (!isSpectrogramStream(stream)) {
    int ok = 1, resample = resamplerNeeded(stream, rate);
    if (stream->numOutputSamples < expectedOutputSamples) {
      int frames = expectedOutputSamples - originalOutput;
      if (remainingSamples > 0) {
        if (resample) {
          int limit = frameLimit(stream->numChannels) - stream->numPitchSamples;
          double nominal = floor(stream->inputPlayTime / stream->samplePeriod -
                                 (targetActive ? stream->stretchFrameError : 0.0) + 0.5);
          /* Keep the pre-FIR length nearest its actual stretch clock when
             possible, but provide sufficient real support for the target. */
          if (!requiredTailFrames(stream, rate, frames, &frames)) return 0;
          if (nominal > frames) {
            if (!(nominal <= limit)) return 0;
            frames = (int)nominal;
          }
        }
        if (!renderStretchTail(stream, frames)) ok = 0;
      }
      if (ok && resample) {
        stream->flushing = 1;
        stream->flushLimit = expectedOutputSamples;
        ok = stream->resamplerMode == SONIC_RESAMPLER_LEGACY ?
             adjustRate(stream, rate, originalOutput) :
             adjustRateCentered(stream, rate, originalOutput);
        stream->flushing = 0;
      }
      if (!ok) {
        stream->numOutputSamples = originalOutput;
        stream->processingFailed = 1;
        return 0;
      }
      if (stream->volume != 1.0f) {
        scaleSamples(stream->outputBuffer + originalOutput * stream->numChannels,
                     (stream->numOutputSamples - originalOutput) * stream->numChannels,
                     stream->volume);
      }
    }
  /* Preserve the separate optional spectrogram analysis contract. */
  } else if (remainingSamples > 0) {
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
  if ((targetActive || exactPending) && stream->numOutputSamples < expectedOutputSamples) {
    stream->numOutputSamples = originalOutput;
    stream->processingFailed = 1;
    return 0;
  }
reset:
  /* Empty input and pitch buffers */
  stream->numInputSamples = 0;
  stream->inputPlayTime = 0.0f;
  stream->timeError = 0.0f;
  stream->stretchFrameError = 0.0;
  stream->numPitchSamples = 0;
  stream->pitchHistory = 0;
  stream->centeredActive = 0;
  stream->ratePhase = 0;
  clearResamplerSmoothing(stream);
  stream->overlapMode = 0;
  stream->overlapRemainder = 0.5;
  stream->durationInputFrames = 0;
  stream->durationReadFrames = 0;
  stream->durationExpected = 0.0;
  stream->durationCompensation = 0.0;
  stream->durationRate = 0.0;
  stream->durationRateChanged = 0;
  stream->durationPrefix = 0;
  stream->durationVariable = 0;
  stream->flushing = 0;
  stream->tailSourceFrames = stream->tailSourcePeriod = 0;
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

#if SONIC_EXACT_DSP
  /* Evaluate adjacent candidates together. For each candidate the order
     of subtraction, fabs, addition and division is unchanged. Independent
     accumulators expose parallel work without reassociating any AMDF sum. */
  for (period = minPeriod; period <= maxPeriod - 3; period += 4) {
    double diffs[4] = {0.0, 0.0, 0.0, 0.0};
    int j;
    for (i = 0; i < period; ++i) {
      double x = (double)samples[i];
      diffs[0] += fabs(x - (double)samples[i + period]);
      diffs[1] += fabs(x - (double)samples[i + period + 1]);
      diffs[2] += fabs(x - (double)samples[i + period + 2]);
      diffs[3] += fabs(x - (double)samples[i + period + 3]);
    }
    /* The three longer candidates have 1, 2 and 3 additional terms. */
    for (j = 0; j < 4; ++j) {
      int p = period + j;
      double diff = diffs[j];
      for (i = period; i < p; ++i) {
        diff += fabs((double)samples[i] - (double)samples[i + p]);
      }
      diff /= p;
      if (p == minPeriod || diff < minDiff) {
        minDiff = diff;
        bestPeriod = p;
      }
      if (diff > maxDiff) maxDiff = diff;
    }
  }
#else
  period = minPeriod;
#endif
  for (; period <= maxPeriod; ++period) {
    double diff = 0.0;
    for (i = 0; i < period; ++i) {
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

/* Estimate the terminal repeat period from real samples only. If fewer
   than two minimum periods are available, use the whole genuine fragment
   rather than pretending an AMDF comparison exists. */
static int boundedTailPeriod(sonicStream stream, sonicSample *in, int frames, int previous) {
  int maxPeriod = frames / 2, minPeriod = stream->minPeriod;
  int i, j, channels = stream->numChannels;
  const sonicSample *samples = in;
  double minDiff, maxDiff;
  if (maxPeriod > stream->maxPeriod) maxPeriod = stream->maxPeriod;
  if (maxPeriod < minPeriod) return previous > 0 && previous <= frames ? previous : frames;
  if (channels > 1) {
    for (i = 0; i < 2 * maxPeriod; ++i) {
      double value = 0.0;
      for (j = 0; j < channels; ++j) value += in[i * channels + j];
      stream->downSampleBuffer[i] = (sonicSample)(value / channels);
    }
    samples = stream->downSampleBuffer;
  }
  return findPitchPeriodInRange(samples, minPeriod, maxPeriod, &minDiff, &maxDiff);
}

/* Same overlap ramp as overlapAdd, with real-source mapping only when a
   flush operation touches the analysis extension. */
static void overlapAudio(sonicStream stream, int frames, sonicSample *out,
                         sonicSample *down, sonicSample *up) {
  int channels = stream->numChannels;
  if (stream->tailSourceFrames) {
    int a = (int)((down - stream->inputBuffer) / channels);
    int b = (int)((up - stream->inputBuffer) / channels);
    int ch, t;
    if (a >= stream->tailSourceFrames || b >= stream->tailSourceFrames ||
        frames > stream->tailSourceFrames - a || frames > stream->tailSourceFrames - b) {
      for (ch = 0; ch < channels; ++ch) {
        for (t = 0; t < frames; ++t) {
#ifdef SONIC_USE_SIN
          double ratio = sin(t * 3.14159265358979323846 / (2 * frames));
#else
          double ratio = (double)t / frames;
#endif
          sonicSample d = stream->inputBuffer[tailSourceIndex(stream, a + t) * channels + ch];
          sonicSample u = stream->inputBuffer[tailSourceIndex(stream, b + t) * channels + ch];
          out[t * channels + ch] = (sonicSample)((double)d * (1.0 - ratio) + (double)u * ratio);
        }
      }
      return;
    }
  }
  overlapAdd(frames, channels, out, down, up);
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

/* While centered filtering is bypassed, remember only the most recent
   unscaled frames, without delaying or modifying the unity output. */
static int rememberUnityHistory(sonicStream stream, int originalNumOutputSamples) {
  int limit = stream->resamplerHistoryFrames;
  int added = stream->numOutputSamples - originalNumOutputSamples;
  int keepNew = added < limit ? added : limit;
  int keepOld = stream->pitchHistory < limit - keepNew ?
                stream->pitchHistory : limit - keepNew;
  int channels = stream->numChannels;
  if (keepNew == 0) return 1;
  if (!enlargeBuffer(&stream->pitchBuffer, &stream->pitchBufferSize,
                     keepOld, keepNew, channels)) return 0;
  memmove(stream->pitchBuffer,
          stream->pitchBuffer + (stream->pitchHistory - keepOld) * channels,
          (size_t)keepOld * channels * sizeof(sonicSample));
  memcpy(stream->pitchBuffer + keepOld * channels,
         stream->outputBuffer + (stream->numOutputSamples - keepNew) * channels,
         (size_t)keepNew * channels * sizeof(sonicSample));
  stream->numPitchSamples = stream->pitchHistory = keepOld + keepNew;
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

/* HQ: a Kaiser-windowed sinc, beta=14 and 384 frames of base support.
   Both cutoff and support scale with the lower of the two Nyquist rates.
   A 2.5% guard band targets a flat response through 95% of that Nyquist
   and strong rejection from Nyquist onward. The window is a read-only
   table of I0(14*sqrt(1-x*x))/I0(14), sampled at x=k/1024, plus one
   analytic guard point for four-point cubic interpolation.
   Generated by tests/generate_kaiser_window.py. */
#define HQ_CUTOFF 0.975
#define KAISER_GRID 1024
static const double kaiserWindow[KAISER_GRID + 2] = {
    1, 0.99999356731935019, 0.99997426950798141, 0.99994210725762422,
    0.99989708172112013, 0.99983919451235792, 0.99976844770618334, 0.99968484383828438,
    0.9995883859050505, 0.9994790773634068, 0.99935692213062033, 0.99922192458408554,
    0.99907408956107768, 0.99891342235848823, 0.99873992873252715, 0.99855361489840599,
    0.99835448752999334, 0.99814255375944161, 0.99791782117679362, 0.99768029782956191,
    0.9974299922222799, 0.99716691331603291, 0.99689107052795833, 0.99660247373072719,
    0.9963011332519921, 0.99598705987381886, 0.99566026483208592, 0.99532075981586243,
    0.99496855696676156, 0.99460366887826579, 0.99422610859503047, 0.99383588961216085,
    0.99343302587446447, 0.99301753177567942, 0.99258942215767687, 0.99214871230963964,
    0.99169541796721672, 0.99122955531165058, 0.9907511409688845, 0.99026019200864046,
    0.98975672594347786, 0.98924076072782186, 0.98871231475697385, 0.98817140686609384,
    0.98761805632915944, 0.98705228285790036, 0.98647410660071266, 0.98588354814154311,
    0.98528062849875431, 0.98466536912396618, 0.98403779190086949, 0.98339791914402175,
    0.98274577359761539, 0.98208137843422361, 0.98140475725352494, 0.98071593408100255,
    0.98001493336661938, 0.97930177998347501, 0.97857649922643408, 0.97783911681073632,
    0.97708965887058086, 0.97632815195768985, 0.97555462303984886, 0.97476909949942547,
    0.97397160913186442, 0.97316218014416234, 0.97234084115331809, 0.97150762118476508,
    0.97066254967077603, 0.96980565644885219, 0.96893697176008675, 0.9680565262475076,
    0.96716435095440112, 0.96626047732261078, 0.96534493719081815, 0.96441776279280111,
    0.96347898675567156, 0.96252864209809241, 0.96156676222847448, 0.96059338094315139,
    0.95960853242453703, 0.95861225123925886, 0.95760457233627483, 0.95658553104496724,
    0.95555516307321997, 0.95451350450547379, 0.9534605918007617, 0.95239646179072768,
    0.95132115167762177, 0.95023469903228253, 0.9491371417920923, 0.94802851825892109,
    0.94690886709704813, 0.94577822733106387, 0.94463663834375722, 0.94348413987398128,
    0.94232077201450226, 0.94114657520983103, 0.93996159025403603, 0.9387658582885382,
    0.9375594207998903, 0.93634231961753633, 0.93511459691155641, 0.93387629519039228,
    0.93262745729855789, 0.93136812641433175, 0.93009834604743424, 0.92881816003668827,
    0.9275276125476617, 0.92622674807029681, 0.92491561141652279, 0.92359424771785015,
    0.92226270242295505, 0.92092102129524178, 0.91956925041039539, 0.91820743615391598,
    0.91683562521864026, 0.91545386460224698, 0.91406220160474849, 0.91266068382596888,
    0.91124935916300553, 0.90982827580767989, 0.90839748224397177, 0.90695702724544147,
    0.9055069598726383, 0.90404732947049593, 0.90257818566571335, 0.90109957836412613,
    0.89961155774806045, 0.89811417427367923, 0.89660747866831303, 0.89509152192777908,
    0.89356635531369044, 0.89203203035074974, 0.89048859882403542, 0.88893611277627349,
    0.88737462450509985, 0.88580418656031013, 0.88422485174110022, 0.88263667309329552,
    0.88103970390656972, 0.87943399771165287, 0.87781960827752958, 0.87619658960862967,
    0.87456499594200454, 0.87292488174449756, 0.87127630170990511, 0.86961931075612631,
    0.86795396402230618, 0.86628031686596874, 0.86459842486014193, 0.86290834379047421,
    0.86121012965234367, 0.85950383864795765, 0.85778952718344648, 0.85606725186594856,
    0.85433706950068899, 0.85259903708804907, 0.85085321182063212, 0.84909965108031926,
    0.84733841243532126, 0.84556955363722208, 0.84379313261801758, 0.84200920748714847,
    0.84021783652852511, 0.83841907819755124, 0.83661299111813736, 0.83479963407971269,
    0.83297906603423033, 0.83115134609316821, 0.82931653352452617, 0.82747468774981725,
    0.82562586834105611, 0.82377013501774288, 0.82190754764384411, 0.82003816622476822,
    0.81816205090434047, 0.81627926196177214, 0.81438985980862877, 0.81249390498579499,
    0.81059145816043499, 0.80868258012295491, 0.80676733178395876, 0.80484577417120473,
    0.80291796842655916, 0.80098397580295022, 0.79904385766131747, 0.79709767546756261,
    0.79514549078949959, 0.79318736529380196, 0.79122336074295108, 0.78925353899218453,
    0.78727796198644284, 0.78529669175731687, 0.7833097904199966, 0.78131732017021871,
    0.7793193432812161, 0.77731592210066769, 0.77530711904764882, 0.77329299660958384,
    0.77127361733919997, 0.76924904385148229, 0.76721933882063131, 0.7651845649770207,
    0.76314478510416106, 0.76110006203566161, 0.75905045865219822, 0.75699603787848135,
    0.75493686268022975, 0.75287299606114433, 0.75080450105988839, 0.74873144074706977,
    0.74665387822222584, 0.74457187661081647, 0.74248549906121475, 0.74039480874170871,
    0.73829986883750276, 0.73620074254772661, 0.73409749308244732, 0.73199018365968749,
    0.72987887750244917, 0.72776363783574094, 0.725644527883613, 0.72352161086619815,
    0.7213949499967558, 0.71926460847872731, 0.7171306495027906, 0.71499313624392946,
    0.71285213185850282, 0.71070769948132406, 0.70855990222274778, 0.70640880316576204,
    0.70425446536309022, 0.70209695183429743, 0.6999363255629083, 0.69777264949352957,
    0.69560598652898353, 0.69343639952744718, 0.69126395129960228, 0.68908870460579186,
    0.6869107221531876, 0.68473006659296376, 0.68254680051748395, 0.68036098645749232,
    0.67817268687931886, 0.67598196418209111, 0.67378888069495779, 0.67159349867432139,
    0.66939588030107999, 0.66719608767788174, 0.66499418282638822, 0.66279022768454754,
    0.66058428410388093, 0.6583764138467777, 0.65616667858380218, 0.65395513989101217,
    0.65174185924728867, 0.64952689803167696, 0.64731031752073875, 0.64509217888591808,
    0.64287254319091658, 0.6406514713890834, 0.63842902432081572, 0.63620526271097178,
    0.63398024716629775, 0.63175403817286546, 0.6295266960935253, 0.62729828116536923,
    0.62506885349720964, 0.6228384730670693, 0.62060719971968692, 0.6183750931640335,
    0.61614221297084504, 0.61390861857016732, 0.6116743692489145, 0.60943952414844416,
    0.60720414226214281, 0.60496828243302914, 0.60273200335136889, 0.60049536355230693,
    0.59825842141351171, 0.596021235152836, 0.59378386282599227, 0.5915463623242414,
    0.58930879137210035, 0.58707120752506148, 0.5848336681673284, 0.58259623050956766,
    0.58035895158667639, 0.57812188825556488, 0.57588509719295544, 0.57364863489319606,
    0.57141255766609278, 0.56917692163475508, 0.56694178273346008, 0.5647071967055306,
    0.56247321910123271, 0.56023990527568701, 0.55800731038679863, 0.55577548939320198,
    0.55354449705222453, 0.55131438791786624, 0.54908521633879603, 0.54685703645636541,
    0.54462990220263985, 0.54240386729844692, 0.5401789852514427, 0.53795530935419333,
    0.53573289268227742, 0.53351178809240352, 0.53129204822054676, 0.52907372548010112,
    0.52685687206005416, 0.52464153992317331, 0.52242778080421581, 0.52021564620815353,
    0.51800518740841794, 0.51579645544516017, 0.51358950112353363, 0.51138437501199197,
    0.50918112744060573, 0.50697980849939928, 0.50478046803670429, 0.50258315565753264,
    0.50038792072196814, 0.49819481234357721, 0.49600387938783735, 0.49381517047058515,
    0.49162873395648349, 0.48944461795750716, 0.48726287033144705, 0.48508353868043491,
    0.48290667034948509, 0.48073231242505771, 0.47856051173363889, 0.47639131484034142,
    0.47422476804752456, 0.47206091739343287, 0.4698998086508544, 0.4677414873257984,
    0.46558599865619243, 0.46343338761059827, 0.46128369888694865, 0.45913697691130245,
    0.45699326583661865, 0.45485260954155282, 0.45271505162926889, 0.45058063542627447,
    0.44844940398127331, 0.44632140006403881, 0.44419666616430553, 0.44207524449068292,
    0.43995717696958553, 0.43784250524418611, 0.43573127067338613, 0.43362351433080748,
    0.43151927700380216, 0.42941859919248421, 0.42732152110877863, 0.42522808267549311,
    0.42313832352540592, 0.421052283000377, 0.4189700001504767, 0.41689151373313466,
    0.41481686221230935, 0.4127460837576758, 0.4106792162438348, 0.40861629724954102,
    0.40655736405694931, 0.40450245365088477, 0.40245160271812819, 0.40040484764672341,
    0.39836222452530456, 0.39632376914244166, 0.39428951698600734, 0.39225950324256181,
    0.39023376279675903, 0.3882123302307704, 0.38619523982373, 0.38418252555119853,
    0.38217422108464644, 0.38017035979095737, 0.37817097473195022, 0.37617609866392143,
    0.37418576403720633, 0.37220000299575895, 0.37021884737675353, 0.3682423287102029,
    0.36627047821859682, 0.36430332681656147, 0.36234090511053418, 0.36038324339846151,
    0.35843037166951391, 0.35648231960381976, 0.35453911657221948, 0.35260079163603741,
    0.35066737354687327, 0.34873889074641262, 0.3468153713662554, 0.34489684322776448,
    0.34298333384193147, 0.34107487040926221, 0.33917147981968138, 0.33727318865245343,
    0.33538002317612486, 0.33349200934848328, 0.33160917281653463, 0.32973153891649992,
    0.32785913267382966, 0.32599197880323577, 0.32413010170874318, 0.32227352548375793,
    0.32042227391115474, 0.31857637046338089, 0.31673583830257979, 0.31490070028073058,
    0.3130709789398069, 0.31124669651195275, 0.30942787491967533, 0.30761453577605652,
    0.30580670038498131, 0.30400438974138316, 0.30220762453150707, 0.30041642513319022,
    0.29863081161615873, 0.29685080374234252, 0.29507642096620645, 0.29330768243509842,
    0.29154460698961482, 0.28978721316398165, 0.28803551918645348, 0.28628954297972781,
    0.28454930216137658, 0.28281481404429415, 0.2810860956371608, 0.27936316364492308,
    0.27764603446928998, 0.27593472420924536, 0.27422924866157544, 0.27252962332141339,
    0.2708358633827988, 0.26914798373925219, 0.26746599898436701, 0.26578992341241492,
    0.26411977101896716, 0.26245555550153205, 0.26079729026020587, 0.25914498839834038,
    0.25749866272322447, 0.25585832574678019, 0.25422398968627458, 0.25259566646504544,
    0.25097336771324147, 0.24935710476857734, 0.24774688867710232, 0.24614273019398381,
    0.2445446397843046, 0.24295262762387404, 0.2413667036000533, 0.23978687731259385,
    0.23821315807449037, 0.23664555491284628, 0.23508407656975366, 0.23352873150318559,
    0.23197952788790199, 0.23043647361636876, 0.22889957629968952, 0.22736884326855034,
    0.2258442815741773, 0.22432589798930638, 0.22281369900916612, 0.2213076908524724,
    0.21980787946243571, 0.21831427050778024, 0.21682686938377552, 0.21534568121327927,
    0.21387071084779255, 0.2124019628685262, 0.21093944158747938, 0.20948315104852858,
    0.2080330950285291, 0.20658927703842642, 0.20515170032437979, 0.20372036786889594,
    0.202295282391974, 0.20087644635226079, 0.19946386194821711, 0.19805753111929381,
    0.19665745554711897, 0.1952636366566943, 0.1938760756176027, 0.19249477334522458,
    0.1911197305019649, 0.18975094749848945, 0.18838842449497076, 0.1870321614023433,
    0.18568215788356837, 0.18433841335490761, 0.18300092698720599, 0.18166969770718339,
    0.18034472419873548, 0.17902600490424225, 0.17771353802588635, 0.17640732152697874,
    0.17510735313329326, 0.17381363033440911, 0.17252615038506119, 0.17124491030649869,
    0.16996990688785113, 0.16870113668750214, 0.16743859603447064, 0.16618228102979968,
    0.16493218754795202, 0.16368831123821317, 0.16245064752610144, 0.16121919161478476,
    0.15999393848650387, 0.15877488290400268, 0.15756201941196485, 0.15635534233845638,
    0.15515484579637492, 0.15396052368490493, 0.15277236969097863, 0.15159037729074284,
    0.15041453975103181, 0.1492448501308451, 0.14808130128283126, 0.14692388585477659,
    0.14577259629109923, 0.14462742483434821, 0.1434883635267073, 0.14235540421150378,
    0.14122853853472195, 0.14010775794652094, 0.13899305370275697, 0.1378844168665099,
    0.13678183830961418, 0.13568530871419338, 0.13459481857419869, 0.13351035819695156,
    0.13243191770468954, 0.13135948703611591, 0.1302930559479524, 0.12923261401649538,
    0.12817815063917531, 0.12712965503611875, 0.12608711625171368, 0.12505052315617746,
    0.12401986444712715, 0.12299512865115277, 0.12197630412539258, 0.12096337905911086,
    0.11995634147527771, 0.11895517923215077, 0.11795988002485908, 0.11697043138698858,
    0.11598682069216908, 0.11500903515566308, 0.11403706183595587, 0.11307088763634672,
    0.11211049930654148, 0.11115588344424635, 0.11020702649676187, 0.10926391476257886,
    0.10832653439297395, 0.10739487139360633, 0.10646891162611476, 0.10554864080971492,
    0.10463404452279705, 0.10372510820452363, 0.10282181715642701, 0.10192415654400702,
    0.10103211139832842, 0.1001456666176178, 0.099264806968859975, 0.098389517089394252,
    0.097519781488509413, 0.096655584549038442, 0.09579691052895177, 0.094943743562950267,
    0.094096067664056232, 0.093253866725203874, 0.092417124520828092, 0.091585824708451821,
    0.090759950830271899, 0.089939486314743217, 0.089124414478161301, 0.088314718526242522,
    0.08751038155570294, 0.086711386555834644, 0.085917716410080044, 0.085129353897603899,
    0.084346281694862787, 0.083568482377172459, 0.082795938420272122, 0.082028632201886442,
    0.081266546003284382, 0.080509662010835606, 0.079757962317563352, 0.079011428924694704,
    0.078270043743207396, 0.077533788595373451, 0.076802645216299481, 0.076076595255463314,
    0.075355620278247354, 0.07463970176746805, 0.073928821124901872, 0.073222959672807092,
    0.072522098655442027, 0.071826219240578942, 0.071135302521014118, 0.070449329516073633,
    0.069768281173114663, 0.069092138369022713, 0.068420881911704354, 0.067754492541575215,
    0.067092950933043502, 0.066436237695988942, 0.065784333377236603, 0.065137218462026192,
    0.064494873375476158, 0.06385727848404299, 0.063224414096975129, 0.062596260467761955,
    0.061972797795577343, 0.06135400622671798, 0.060739865856036183, 0.060130356728367286,
    0.059525458839951417, 0.058925152139849668, 0.058329416531354511, 0.05773823187339451,
    0.057151577981933044, 0.056569434631361243, 0.055991781555884877, 0.055418598450905049,
    0.054849864974393071, 0.054285560748258764, 0.053725665359712807, 0.053170158362622524,
    0.052619019278861479, 0.052072227599652431, 0.051529762786903889, 0.050991604274540039,
    0.050457731469824074, 0.049928123754674682, 0.049402760486976005, 0.048881621001880565,
    0.048364684613105433, 0.04785193061422139, 0.047343338279935185, 0.046838886867364697,
    0.046338555617306952, 0.045842323755499112, 0.045350170493872147, 0.044862075031797323,
    0.044378016557325317, 0.043897974248418119, 0.043421927274173294, 0.042949854796041097,
    0.042481735969033818, 0.042017549942927696, 0.041557275863457331, 0.041100892873502291,
    0.040648380114266212, 0.040199716726448023, 0.039754881851405549, 0.039313854632311226,
    0.038876614215300004, 0.038443139750609444, 0.038013410393711686, 0.037587405306437734,
    0.037165103658093557, 0.036746484626568272, 0.036331527399434162, 0.035920211175038755,
    0.035512515163588547, 0.035108418588224853, 0.034707900686091211, 0.034310940709392709,
    0.033917517926447018, 0.033527611622727188, 0.033141201101896042, 0.032758265686832336,
    0.032378784720648535, 0.032002737567700154, 0.031630103614586763, 0.031260862271144517,
    0.030894992971430228, 0.030532475174697003, 0.03017328836636134, 0.029817412058961702,
    0.02946482579310861, 0.029115509138426136, 0.028769441694484824, 0.028426603091726049,
    0.02808697299237773, 0.027750531091361479, 0.027417257117191056, 0.027087130832862204,
    0.026760132036733848, 0.026436240563400552, 0.026115436284556388, 0.025797699109850008,
    0.0254830089877311, 0.025171345906288077, 0.024862689894077066, 0.024557021020942163,
    0.024254319398826985, 0.023954565182577412, 0.023657738570735685, 0.023363819806325629,
    0.023072789177629296, 0.022784627018954669, 0.022499313711394745, 0.022216829683577792,
    0.021937155412408895, 0.021660271423802717, 0.021386158293407509, 0.021114796647320386,
    0.020846167162793819, 0.02058025056893344, 0.02031702764738702, 0.02005647923302481,
    0.019798586214611072, 0.019543329535466916, 0.019290690194124445, 0.019040649244972119,
    0.018793187798891511, 0.018548287023885314, 0.018305928145696652, 0.01806609244841979,
    0.017828761275102089, 0.017593916028337427, 0.017361538170850871, 0.017131609226074821,
    0.016904110778716487, 0.016679024475316797, 0.016456332024800725, 0.016236015199019054,
    0.016018055833281634, 0.015802435826882018, 0.015589137143613685, 0.015378141812277738,
    0.015169431927182111, 0.014962989648632349, 0.014758797203413948, 0.014556836885266281,
    0.014357091055348152, 0.014159542142694949, 0.013964172644667495, 0.013770965127392551,
    0.013579902226195015, 0.013390966646021895, 0.013204141161857967, 0.013019408619133279,
    0.012836751934122412, 0.012656154094335587, 0.012477598158901652, 0.012301067258942923,
    0.012126544597941949, 0.011954013452100244, 0.011783457170688958, 0.011614859176391585,
    0.011448202965638681, 0.011283472108934647, 0.011120650251176626, 0.010959721111965512,
    0.010800668485909132, 0.010643476242917609, 0.010488128328490963, 0.010334608763998962,
    0.010182901646953282, 0.010032991151271983, 0.0098848615275363601, 0.0097384971032401877,
    0.0095938822830314158, 0.0094510015489463143, 0.0093098394606361511, 0.0091703806555864017,
    0.0090326098493285732, 0.0088965118356445962, 0.0087620714867639518, 0.0086292737535534313,
    0.0084981036656996897, 0.0083685463318845469, 0.0082405869399531234, 0.0081142107570748405,
    0.0079894031298973107, 0.0078661494846931843, 0.0077444353274999664, 0.007624246244252883,
    0.0075055679009107907, 0.0073883860435752244, 0.0072726864986025746, 0.0071584551727094832,
    0.0070456780530714705, 0.0069343412074148545, 0.0068244307841019876, 0.0067159330122098905,
    0.0066088342016022783, 0.0065031207429950728, 0.0063987791080154111, 0.0062957958492542215,
    0.0061941576003123836, 0.006093851075840556, 0.005994863071572684, 0.0058971804643532444,
    0.005800790212158298, 0.0057056793541103538, 0.0056118350104871276, 0.0055192443827242277,
    0.0054278947534118147, 0.0053377734862852938, 0.0052488680262100709, 0.0051611658991604376,
    0.0050746547121926265, 0.0049893221534120825, 0.0049051559919349981, 0.0048221440778441864,
    0.0047402743421392909, 0.004659534796681436, 0.0045799135341323292, 0.0045013987278878899,
    0.0044239786320064327, 0.0043476415811314756, 0.0042723759904092079, 0.0041981703554006726,
    0.0041250132519887305, 0.0040528933362798201, 0.0039817993445006011, 0.0039117200928895082,
    0.003842644477583282, 0.0037745614744985122, 0.0037074601392082587, 0.0036413296068137915,
    0.0035761590918115091, 0.0035119378879550768, 0.0034486553681128468, 0.0033863009841206037,
    0.0033248642666296869, 0.0032643348249505534, 0.0032047023468918111, 0.0031459565985947962,
    0.003088087424363731, 0.0030310847464915221, 0.0029749385650812464, 0.0029196389578633767,
    0.0028651760800088052, 0.0028115401639377071, 0.0027587215191242978, 0.0027067105318975462,
    0.0026554976652378784, 0.0026050734585699401, 0.0025554285275514554, 0.0025065535638582469,
    0.0024584393349654536, 0.0024110766839250163, 0.0023644565291394627, 0.0023185698641320601,
    0.0022734077573133755, 0.002228961351744304, 0.0021852218648956059, 0.0021421805884040165,
    0.0020998288878249678, 0.002058158202381981, 0.0020171600447127791, 0.0019768260006121658,
    0.001937147728771733, 0.0018981169605164321, 0.0018597254995380719, 0.0018219652216257913,
    0.0017848280743935515, 0.0017483060770047049, 0.0017123913198936885, 0.0016770759644848892,
    0.0016423522429087354, 0.0016082124577150626, 0.0015746489815838015, 0.0015416542570330419,
    0.0015092207961245163, 0.0014773411801665586, 0.0014460080594145839, 0.0014152141527691345,
    0.0013849522474715526, 0.001355215198797314, 0.0013259959297470809, 0.0012972874307355211,
    0.0012690827592779362, 0.0012413750396747551, 0.001214157462693932, 0.0011874232852513045,
    0.0011611658300889529, 0.0011353784854516117, 0.0011100547047611792, 0.0010851880062893726,
    0.0010607719728285723, 0.0010368002513609087, 0.0010132665527256279, 0.0009901646512847943,
    0.00096748838458736246, 0.00094523165303167652, 0.00092338841952643402, 0.00090195270915016245,
    0.0008809186088092534, 0.00086028026689459925, 0.00084003189293687557, 0.00082016775726051429,
    0.00080068219063641241, 0.00078156958393341841, 0.00076282438776864093, 0.00074444111215662306,
    0.00072641432615742376, 0.00070873865752365227, 0.00069140879234649388, 0.00067441947470077337,
    0.00065776550628909435, 0.00064144174608510047, 0.00062544310997589454, 0.00060976457040366283,
    0.0005944011560065402, 0.00057934795125875961, 0.000564600096110126, 0.0005501527856248546,
    0.00053600126961981132, 0.00052214085230219902, 0.00050856689190672459, 0.00049527480033228924,
    0.00048226004277823769, 0.00046951813738020719, 0.00045704465484561278, 0.00044483521808880708,
    0.00043288550186595297, 0.00042119123240964428, 0.00040974818706331398, 0.0003985521939154644,
    0.00038759913143375675, 0.000376884928098996, 0.00036640556203904604, 0.00035615706066271179,
    0.00034613550029362176, 0.00033633700580414739, 0.00032675775024939224, 0.00031739395450128624,
    0.00030824188688281866, 0.00029929786280244214, 0.00029055824438868285, 0.00028201944012498843,
    0.00027367790448484623, 0.00026553013756720528, 0.00025757268473223187, 0.00024980213623743266,
    0.00024221512687417506, 0.00023480833560463624, 0.00022757848519921128, 0.00022052234187441147,
    0.00021363671493128183, 0.00020691845639436772, 0.00020036446065126067, 0.00019397166409275123,
    0.0001877370447536184, 0.00018165762195408356, 0.00017573045594195731, 0.00016995264753550632,
    0.00016432133776706807, 0.00015883370752744051, 0.00015348697721107287, 0.00014827840636208448,
    0.0001432052933211373, 0.00013826497487318844, 0.00013345482589614694, 0.00012877225901046125,
    0.00012421472422966104, 0.00011977970861187817, 0.00011546473591237084, 0.00011126736623707469,
    0.00010718519569720406, 0.00010321585606492666, 9.9357014430134121e-05, 9.5606372858331266e-05,
    9.1961668049665712e-05, 8.8420670999119654e-05, 8.4981186657885497e-05, 8.1641053595946068e-05,
    7.8398143665880384e-05, 7.5250361667915139e-05, 7.219564501624244e-05, 6.9231963406622994e-05,
    6.6357318485294617e-05, 6.3569743519204945e-05, 6.0867303067587226e-05, 5.824809265489753e-05,
    5.5710238445131655e-05, 5.3251896917539387e-05, 5.0871254543753691e-05, 4.8566527466351909e-05,
    4.6335961178865886e-05, 4.41778302072574e-05, 4.209043779287526e-05, 4.0072115576909783e-05,
    3.8121223286360264e-05, 3.6236148421530691e-05, 3.4415305945068591e-05, 3.2657137972561567e-05,
    3.0960113464705942e-05, 2.9322727921061276e-05, 2.7743503075404619e-05, 2.6220986592697695e-05,
    2.4753751767680118e-05, 2.3340397225101353e-05, 2.1979546621603834e-05, 2.0669848349269331e-05,
    1.9409975240840426e-05, 1.8198624276628507e-05, 1.7034516293119554e-05, 1.5916395693288578e-05,
    1.4843030158633285e-05, 1.3813210362937308e-05, 1.2825749687772958e-05, 1.1879483939753215e-05,
    1.0973271069542362e-05, 1.0105990892634362e-05, 9.2765448119078195e-06, 8.4838555419660273e-06,
    7.7268668352703676e-06, 7.0045432100749983e-06,
};

static double kaiserWeight(double grid) {
  int k;
  double a, b, c, d, f;
  if (grid >= KAISER_GRID) return kaiserWindow[KAISER_GRID];
  k = (int)grid;
  f = grid - k;
  a = kaiserWindow[k == 0 ? 1 : k - 1];
  b = kaiserWindow[k];
  c = kaiserWindow[k + 1];
  d = kaiserWindow[k + 2];
  /* Four-point Lagrange interpolation; reflect the even window at zero. */
  return b + f * ((-2.0*a - 3.0*b + 6.0*c - d) / 6.0 +
         f * ((a - 2.0*b + c) * 0.5 +
         f * (-a + 3.0*b - 3.0*c + d) / 6.0));
}

static void hqInterpolate(sonicStream stream, int position, double fraction,
                          double radius, double cutoff, double sincSin,
                          double sincCos, sonicSample *out) {
  int channels = stream->numChannels;
  int i, j;
  int first = (int)ceil(fraction - radius);
  int last = (int)floor(fraction + radius);
  double argStep = HANN_PI * cutoff;
  double gridStep = (double)KAISER_GRID / radius;
  double z = argStep * (first - fraction);
  double sn = sin(z), cs = cos(z);
  double sum = 0.0, accum[SONIC_MAX_CHANNELS];
  for (j = 0; j < channels; ++j) accum[j] = 0.0;
  for (i = first; i <= last; ++i) {
    double x = i - fraction;
    double arg = argStep * x;
    double weight = (fabs(arg) < 1e-8 ? 1.0 : sn / arg) *
                    kaiserWeight(fabs(x) * gridStep);
    double nextSn = sn * sincCos + cs * sincSin;
    sum += weight;
    if (i >= -position && i < stream->numPitchSamples - position) {
      const sonicSample *in = stream->pitchBuffer + (position + i) * channels;
      for (j = 0; j < channels; ++j) accum[j] += (double)in[j] * weight;
    }
    cs = cs * sincCos - sn * sincSin;
    sn = nextSn;
  }
  for (j = 0; j < channels; ++j) out[j] = (sonicSample)(accum[j] / sum);
}

#if SONIC_EXACT_FIR_CACHE
/* A call-local bank for at most two exactly recurring Q16.48 fractions.
   Never quantize a fraction or change any coefficient. Limit stack use and
   keep the small-arena configuration on its original uncached path. */
#define FIR_CACHE_MAX_TAPS 1025
struct centeredKernel {
  uint64_t phase;
  int valid, first, last;
  double sum;
  double weights[FIR_CACHE_MAX_TAPS];
};

/* The same recurrence and accumulation order as the direct kernels. Store
   the unnormalized double weights, including those outside real input.
   The direct-filter reference build and partition tests check equivalence. */
static void buildCenteredKernel(struct centeredKernel *kernel, int hq,
                                uint64_t phase, double fraction, double radius,
                                double cutoff, double sincSin, double sincCos,
                                double winSin, double winCos) {
  int i, first = (int)ceil(fraction - radius), last = (int)floor(fraction + radius);
  double sum = 0.0;
  kernel->first = first;
  kernel->last = last;
  if (hq) {
    double argStep = HANN_PI * cutoff;
    double gridStep = (double)KAISER_GRID / radius;
    double z = argStep * (first - fraction);
    double sn = sin(z), cs = cos(z);
    for (i = first; i <= last; ++i) {
      double x = i - fraction;
      double arg = argStep * x;
      double weight = (fabs(arg) < 1e-8 ? 1.0 : sn / arg) *
                      kaiserWeight(fabs(x) * gridStep);
      double nextSn = sn * sincCos + cs * sincSin;
      sum += weight;
      kernel->weights[i - first] = weight;
      cs = cs * sincCos - sn * sincSin;
      sn = nextSn;
    }
  } else {
    double x = first - fraction;
    double z = HANN_PI * cutoff * x;
    double sn = sin(z), cs = cos(z);
    double wn = sin(HANN_PI * x / radius), wc = cos(HANN_PI * x / radius);
    for (i = first; i <= last; ++i) {
      double arg = HANN_PI * cutoff * (i - fraction);
      double weight = (fabs(arg) < 1e-8 ? 1.0 : sn / arg) * (0.5 + 0.5 * wc);
      double nextSn = sn * sincCos + cs * sincSin;
      double nextWn = wn * winCos + wc * winSin;
      sum += weight;
      kernel->weights[i - first] = weight;
      cs = cs * sincCos - sn * sincSin;
      sn = nextSn;
      wc = wc * winCos - wn * winSin;
      wn = nextWn;
    }
  }
  kernel->sum = sum;
  kernel->phase = phase;
  kernel->valid = 1;
}

static void applyCenteredKernel(sonicStream stream, int position,
                                const struct centeredKernel *kernel, sonicSample *out) {
  int channels = stream->numChannels;
  int first = kernel->first < -position ? -position : kernel->first;
  int end = stream->numPitchSamples - position - 1;
  int last = kernel->last < end ? kernel->last : end;
  int i, j;
  /* On the common mono/stereo paths keep independent accumulators in
     registers. The tap order and final division remain unchanged. */
  if (channels == 1) {
    double a = 0.0;
    for (i = first; i <= last; ++i) {
      a += (double)stream->pitchBuffer[position + i] * kernel->weights[i - kernel->first];
    }
    out[0] = (sonicSample)(a / kernel->sum);
  } else if (channels == 2) {
    double a = 0.0, b = 0.0;
    for (i = first; i <= last; ++i) {
      const sonicSample *in = stream->pitchBuffer + (position + i) * 2;
      double weight = kernel->weights[i - kernel->first];
      a += (double)in[0] * weight;
      b += (double)in[1] * weight;
    }
    out[0] = (sonicSample)(a / kernel->sum);
    out[1] = (sonicSample)(b / kernel->sum);
  } else {
    double accum[SONIC_MAX_CHANNELS];
    for (j = 0; j < channels; ++j) accum[j] = 0.0;
    for (i = first; i <= last; ++i) {
      const sonicSample *in = stream->pitchBuffer + (position + i) * channels;
      double weight = kernel->weights[i - kernel->first];
      for (j = 0; j < channels; ++j) accum[j] += (double)in[j] * weight;
    }
    for (j = 0; j < channels; ++j) out[j] = (sonicSample)(accum[j] / kernel->sum);
  }
}
#endif

/* The logical cursor starts at the first real input frame, not the center
   of a forward-only buffer. History is excluded from pending duration.
   While streaming, only evaluate a frame after its future support exists.
   On flush, samples outside the available buffer are implicitly zero. */
static int adjustRateCenteredCore(sonicStream stream, double rate,
                              int originalNumOutputSamples
#if SONIC_EXACT_FIR_CACHE
                              , struct centeredKernel *cache
#endif
                              ) {
  double scale = rate > 1.0 ? rate : 1.0;
  int hq = stream->resamplerMode == SONIC_RESAMPLER_HQ;
  double radius = (hq ? HQ_RADIUS : HANN_RADIUS) * scale;
  double cutoff = hq ? HQ_CUTOFF / scale : (rate > 1.0 ? 0.90 / rate : 1.0);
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
  stream->centeredActive = 1;
  end = stream->numPitchSamples - (stream->flushing ? 0 : half);

  for (position = stream->pitchHistory; position < end; ++position) {
    while (stream->ratePhase < RATE_PHASE_ONE) {
      double fraction = (double)stream->ratePhase / (double)RATE_PHASE_ONE;
      double frameCutoff = cutoff, frameSincSin = sincSin, frameSincCos = sincCos;
      sonicSample *out;
      if (stream->flushing && stream->numOutputSamples >= stream->flushLimit) return 1;
      if (!enlargeOutputBufferIfNeeded(stream, 1)) return 0;
      out = stream->outputBuffer + stream->numOutputSamples * channels;
      /* Keep the same radius, sample center and step as the ordinary FIR.
         A narrower temporary cutoff requires no additional lookahead. */
      if (stream->resamplerSmoothingFrames) {
        frameCutoff = releasedResamplerCutoff(stream, cutoff);
        if (frameCutoff != cutoff) {
          frameSincSin = sin(HANN_PI * frameCutoff);
          frameSincCos = cos(HANN_PI * frameCutoff);
        }
      }
#if SONIC_EXACT_FIR_CACHE
      if (cache != NULL && frameCutoff == cutoff) {
        uint64_t phase = stream->ratePhase;
        struct centeredKernel *kernel = cache + ((phase & (RATE_PHASE_ONE / 2)) != 0);
        if (!kernel->valid || kernel->phase != phase) {
          buildCenteredKernel(kernel, hq, phase, fraction, radius, cutoff,
                              sincSin, sincCos, winSin, winCos);
        }
        applyCenteredKernel(stream, position, kernel, out);
      } else
#endif
      if (hq) {
        hqInterpolate(stream, position, fraction, radius, frameCutoff,
                      frameSincSin, frameSincCos, out);
      } else {
        hannInterpolate(stream, position, fraction, radius, frameCutoff,
                        frameSincSin, frameSincCos, winSin, winCos, out);
      }
      stream->ratePhase += step;
      stream->numOutputSamples++;
    }
    stream->ratePhase -= RATE_PHASE_ONE;
  }
  /* Preserve the current filter support and any configured additional
     reserve for future ratio increases. Missing past is zero-extended. */
  if (stream->resamplerHistoryFrames > half) half = stream->resamplerHistoryFrames;
  keep = position < half ? position : half;
  removePitchSamples(stream, position - keep);
  stream->pitchHistory = keep;
  return 1;
}

#if SONIC_EXACT_FIR_CACHE
/* Keep the bounded cache off the ordinary path's stack where supported. */
#if defined(_MSC_VER)
__declspec(noinline)
#elif defined(__GNUC__) || defined(__clang__)
__attribute__((noinline))
#endif
static int adjustRateCenteredCached(sonicStream stream, double rate, int originalNumOutputSamples) {
  struct centeredKernel cache[2];
  cache[0].valid = cache[1].valid = 0;
  return adjustRateCenteredCore(stream, rate, originalNumOutputSamples, cache);
}
#endif

static int adjustRateCentered(sonicStream stream, double rate, int originalNumOutputSamples) {
#if SONIC_EXACT_FIR_CACHE
  double scale = rate > 1.0 ? rate : 1.0;
  double radius = (stream->resamplerMode == SONIC_RESAMPLER_HQ ? HQ_RADIUS : HANN_RADIUS) * scale;
  double pending = (double)stream->numPitchSamples - stream->pitchHistory +
                   stream->numOutputSamples - originalNumOutputSamples;
  double scaledStep = rate * (double)RATE_PHASE_ONE;
  /* Integer/half-integer fractional steps have one/two exact phases.
     Require enough available centers to amortize creating the bank. */
  if (radius <= (FIR_CACHE_MAX_TAPS - 1) / 2 &&
      pending - (stream->flushing ? 0 : ceil(radius)) >= 8.0 * scale &&
      scaledStep >= 1.0 && scaledStep < (double)(UINT64_MAX - RATE_PHASE_ONE)) {
    uint64_t step = (uint64_t)(scaledStep + 0.5);
    if ((step & (RATE_PHASE_ONE / 2 - 1)) == 0)
      return adjustRateCenteredCached(stream, rate, originalNumOutputSamples);
  }
  return adjustRateCenteredCore(stream, rate, originalNumOutputSamples, NULL);
#else
  return adjustRateCenteredCore(stream, rate, originalNumOutputSamples);
#endif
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
  overlapAudio(stream, newSamples,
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
    copyAudioFrames(stream, out, samples, period);
    out += period * numChannels;
  }
  overlapAudio(stream, newSamples, out, samples + period * numChannels, samples);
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

  /* Carry the actual pre-FIR timing error into the existing PICOLA
     copy/overlap scheduler when parameters vary. The outer-regime overlap
     rounding and the fixed-parameter path remain unchanged. */
  if (mode == 0 && stream->durationVariable && !stream->flushing &&
      !isSpectrogramStream(stream)) {
    stream->timeError = stream->stretchFrameError * stream->samplePeriod;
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

/* Flush the real queued tail through the existing PICOLA scheduler.
   A zero analysis extension supports the unchanged period detector. The
   audio wrappers map every out-of-range copy/overlap source back onto the
   last actual pitch period, so padding cannot appear in the waveform.
   Never do this when there was no real original input at flush entry. */
static int renderStretchTail(sonicStream stream, int frames) {
  int real = stream->numInputSamples, channels = stream->numChannels;
  int start = stream->numOutputSamples, padding = 2 * stream->maxRequired, ok;
  double speed = bufferedStretchSpeed(stream);
  if (frames == 0) return 1;
  if (real <= 0 || !enlargeOutputBufferIfNeeded(stream, frames)) return 0;
  stream->tailSourcePeriod = boundedTailPeriod(stream, stream->inputBuffer, real, stream->prevPeriod);
  stream->tailSourceFrames = real;
  if (speed >= 0.99999 && speed <= 1.00001) {
    copyAudioFrames(stream, stream->outputBuffer + start * channels,
                    stream->inputBuffer, frames);
    stream->numOutputSamples += frames;
    ok = 1;
  } else {
    if (!enlargeInputBufferIfNeeded(stream, padding)) {
      stream->tailSourceFrames = stream->tailSourcePeriod = 0;
      return 0;
    }
    memset(stream->inputBuffer + real * channels, 0,
           (size_t)padding * channels * sizeof(sonicSample));
    stream->numInputSamples += padding;
    stream->inputPlayTime += padding * stream->samplePeriod / speed;
    stream->flushing = 1;
    ok = changeSpeed(stream, speed, start + frames);
    stream->flushing = 0;
    if (stream->numOutputSamples > start + frames) stream->numOutputSamples = start + frames;
    if (stream->numOutputSamples != start + frames) ok = 0;
  }
  stream->tailSourceFrames = stream->tailSourcePeriod = 0;
  return ok;
}

/* Resample as many pitch periods as we have buffered on the input.  Return 0 if
   we fail to resize an input or output buffer.  Also scale the output by the
   volume. */
static int processStreamInput(sonicStream stream) {
  int originalNumOutputSamples = stream->numOutputSamples;
  int originalNumInputSamples = stream->numInputSamples;
  double rate = (double)stream->rate * stream->pitch;
  double localSpeed;
  int outputLimit = frameLimit(stream->numChannels);

  if (stream->numInputSamples == 0) {
    return 1;
  }
  observeDurationRate(stream, rate);
  localSpeed = fixedDurationActive(stream) ?
      (double)stream->speed / stream->pitch :
      stream->numInputSamples * stream->samplePeriod / stream->inputPlayTime;
  if (!(localSpeed > 0.0f && localSpeed <= FLT_MAX)) goto failed;
  if (stream->flushing && !isSpectrogramStream(stream)) {
    double needed = stream->flushLimit - originalNumOutputSamples;
    if (resamplerNeeded(stream, rate)) {
      needed = ceil(needed * rate + (double)stream->ratePhase / (double)RATE_PHASE_ONE) +
               (stream->resamplerMode == SONIC_RESAMPLER_LEGACY ? SINC_FILTER_POINTS : 0) -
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
  /* Account for actual generated/consumed frames before resampling. Use
     the requested buffered speed, not the current setter or FIR clock.
     Flush padding is not real input and is excluded. */
  if (!stream->flushing && !isSpectrogramStream(stream)) {
    stream->stretchFrameError += (stream->numOutputSamples - originalNumOutputSamples) -
        (originalNumInputSamples - stream->numInputSamples) / localSpeed;
  }
  /* If a resampled segment still has pending pitch samples, keep them in
     order even when the effective rate changes back to unity. This retains
     the FIR path until flush/reset rather than stranding the old queue. */
  if (resamplerNeeded(stream, rate)) {
    if (stream->resamplerMode != SONIC_RESAMPLER_LEGACY) {
      if (!adjustRateCentered(stream, rate, originalNumOutputSamples)) goto failed;
    } else if (!adjustRate(stream, rate, originalNumOutputSamples)) goto failed;
  } else if (stream->resamplerMode != SONIC_RESAMPLER_LEGACY &&
             stream->resamplerHistoryFrames > 0) {
    if (!rememberUnityHistory(stream, originalNumOutputSamples)) goto failed;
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
    double increment, next;
    if (stream->durationInputFrames == 0) {
      stream->durationPrefix = stream->numOutputSamples;
      stream->durationRate = (double)stream->rate * stream->pitch;
    }
    if ((uint64_t)numSamples > UINT64_MAX - stream->durationInputFrames) {
      stream->durationVariable = stream->durationRateChanged = 1;
    } else {
      stream->durationInputFrames += (uint64_t)numSamples;
    }
    increment = numSamples / ((double)stream->speed * stream->rate) -
                stream->durationCompensation;
    next = stream->durationExpected + increment;
    stream->durationCompensation = (next - stream->durationExpected) - increment;
    stream->durationExpected = next;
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
