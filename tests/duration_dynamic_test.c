/* SonicFloat variable-tempo duration, real-tail and queue API tests.
   Apache-2.0. All signals are synthetic. */
#include "sonic.h"
#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAX_BLOCK 2048
#define PI 3.14159265358979323846264338327950288

static int readAll(sonicStream s) {
  sonicSample out[1024];
  int got,total=0;
  while ((got=sonicReadNativeFromStream(s,out,1024))>0) {
    int i;
    for(i=0;i<got;++i) assert(out[i]==out[i] && fabs((double)out[i])<10);
    total+=got;
  }
  return total;
}

/* Exact cumulative duration while time-stretch input remains; constant
   effective ratio through rate/pitch pairs, changes on write boundaries.
   Also keep finalized previous-segment output unread at start. */
static void tempo(int mode, int viaPitch, float effRate, int readOften) {
  const float speeds[]={1.4f,.7f,1.2f,.45f,2.3f,.81f,1.75f,.63f};
  const int blocks[]={101,499,797,109,1531,877,277,113};
  sonicSample in[MAX_BLOCK];
  sonicStream s=sonicCreateStream(48000,1);
  int i,j,n,total=0,pos=0,expected,prefix=17,forecast,remaining;
  double ideal=prefix;
  assert(s && sonicSetResamplerMode(s,mode));
  for (i=0;i<prefix;++i) in[i]=(sonicSample).25;
  assert(sonicWriteNativeToStream(s,in,prefix));
  assert(sonicFlushStream(s) && sonicSamplesAvailable(s)==prefix);
  for(i=0;i<8;++i) {
    float pitch=viaPitch?(i%2?2.f:.5f):1.f;
    float rate=effRate/pitch;
    n=blocks[i];
    sonicSetSpeed(s,speeds[i]);sonicSetPitch(s,pitch);sonicSetRate(s,rate);
    for(j=0;j<n;++j)
      in[j]=(sonicSample)(.5*sin((pos+j)*.031)+.12*sin((pos+j)*.11));
    pos+=n;
    assert(sonicWriteNativeToStream(s,in,n));
    ideal+=n/((double)speeds[i]*rate);
    if(readOften && i%3==0) total+=readAll(s);
    assert(total+sonicSamplesAvailable(s)<=(int)floor(ideal+.5));
    assert(sonicGetPendingInputFrames(s)>=0);
  }
  /* A setter alone cannot retroactively relabel accepted input time. */
  sonicSetSpeed(s,3);
  expected=(int)floor(ideal+.5);
  forecast=sonicGetRemainingOutputFrames(s);
  remaining=sonicGetPendingInputFrames(s);
  assert(forecast>=0 && total+forecast<=expected);
  if(remaining>0) assert(total+forecast==expected);
  assert(sonicFlushStream(s));
  assert(sonicSamplesAvailable(s)==forecast);
  total+=readAll(s);
  assert(total<=expected);
  if(remaining>0) assert(total==expected);
  assert(sonicGetRemainingOutputFrames(s)==0);
  assert(sonicGetPendingInputFrames(s)==0);
  assert(sonicGetPendingResamplerFrames(s)==0);
  assert(sonicFlushStream(s) && sonicSamplesAvailable(s)==0);
  sonicDestroyStream(s);
}

/* A measured transition sequence crossed the fast outer regime twice and
   lost 58 real frames at unity FIR rate in 5c.2a. Carry the pre-FIR clock
   into ordinary PICOLA rather than discarding that accumulated error. */
static void clock_carry(int mode, float rate) {
  const float speeds[]={1.75f,1.15f,1.75f,1.75f,.8f,4.f,1.f,2.5f,4.f,1.75f,1.15f,1.15f,1.f,.8f};
  const int blocks[]={888,581,249,1337,1048,165,566,793,971,496,669,1561,1746,642};
  sonicSample in[MAX_BLOCK];
  sonicStream s=sonicCreateStream(48000,1);
  int i,j,pos=0,total=0,forecast,expected;
  double ideal=0;
  assert(s && sonicSetResamplerMode(s,mode));
  sonicSetRate(s,rate);
  for(i=0;i<14;++i) {
    sonicSetSpeed(s,speeds[i]);
    for(j=0;j<blocks[i];++j)
      in[j]=(sonicSample)(.6*sin((pos+j)*.031)+.1*sin((pos+j)*.067));
    pos+=blocks[i];
    assert(sonicWriteNativeToStream(s,in,blocks[i]));
    ideal+=blocks[i]/((double)speeds[i]*rate);
    if(i%3==0) total+=readAll(s);
  }
  sonicSetSpeed(s,3.f);
  expected=(int)floor(ideal+.5);
  forecast=sonicGetRemainingOutputFrames(s);
  assert(forecast>=0 && total+forecast==expected);
  assert(sonicFlushStream(s) && sonicSamplesAvailable(s)==forecast);
  total+=readAll(s);
  assert(total==expected);
  sonicDestroyStream(s);
}

/* Deliberate empty-buffer underproduction case. Do not invent output after
   all original input is consumed; a nominal length shortfall may remain. */
static void empty_tail(int mode) {
  sonicSample in[1024];
  sonicStream s=sonicCreateStream(48000,1);
  int i,total=0,forecast,ideal=(int)floor(1000/(double)1.15f+32*1024+.5);
  assert(s && sonicSetResamplerMode(s,mode));
  for(i=0;i<1024;++i) in[i]=(sonicSample).25;
  sonicSetSpeed(s,1.15f);
  assert(sonicWriteNativeToStream(s,in,1000));total+=readAll(s);
  sonicSetSpeed(s,1);
  for(i=0;i<32;++i) {
    assert(sonicWriteNativeToStream(s,in,1024));total+=readAll(s);
  }
  assert(sonicGetPendingInputFrames(s)==0);
  assert(sonicGetPendingResamplerFrames(s)==0);
  forecast=sonicGetRemainingOutputFrames(s);
  assert(forecast==0 && total<=ideal);
  assert(sonicFlushStream(s) && sonicSamplesAvailable(s)==0);
  printf("empty real tail mode=%d ideal=%d emitted=%d shortfall=%d synthetic=0\n",mode,ideal,total,ideal-total);
  sonicDestroyStream(s);
}

/* Constant stereo DC detects padded analysis samples leaking into audio.
   Cover very short clips, both quality settings and all FIR selections at
   unity effective rate. The untouched streaming output and terminal output
   must preserve the same DC level in both native precisions. */
static void dc_tail(int mode) {
  const float speeds[]={.25f,.5f,.8f,1.15f,1.75f,2.5f,4.f,10.f};
  const int lengths[]={1,2,7,37,333,1000,2048};
  sonicSample in[2*257],out[2*257];
  int i,j,q,a,b,pos,k,got,total,forecast,expected;
  for(i=0;i<257;++i) { in[2*i]=(sonicSample).25; in[2*i+1]=(sonicSample)-.125; }
  for(q=0;q<2;++q) for(a=0;a<8;++a) for(b=0;b<7;++b) {
    sonicStream s=sonicCreateStream(22050,2);
    assert(s && sonicSetResamplerMode(s,mode));
    sonicSetQuality(s,q); sonicSetSpeed(s,speeds[a]);
    total=0;
    for(pos=0;pos<lengths[b];pos+=k) {
      k=lengths[b]-pos; if(k>257) k=257;
      assert(sonicWriteNativeToStream(s,in,k));
    }
    forecast=sonicGetRemainingOutputFrames(s);
    expected=(int)floor(lengths[b]/(double)speeds[a]+.5);
    assert(forecast==expected && sonicFlushStream(s));
    while((got=sonicReadNativeFromStream(s,out,257))>0) {
      for(j=0;j<got;++j) {
        assert(fabs((double)out[2*j]-.25)<1e-12);
        assert(fabs((double)out[2*j+1]+.125)<1e-12);
      }
      total+=got;
    }
    assert(total==forecast && sonicGetPendingInputFrames(s)==0);
    assert(sonicGetPendingResamplerFrames(s)==0);
    assert(sonicGetRemainingOutputFrames(s)==0);
    assert(sonicFlushStream(s) && sonicSamplesAvailable(s)==0);
    sonicDestroyStream(s);
  }
  printf("real stereo DC tail mode=%d: 112 cases passed\n",mode);
}

/* Regression: fixed speed can exhaust the raw queue in ordinary PICOLA
   before reaching the nominal target. No extra zero/repeated audio then. */
static void fixed_empty_tail(int mode) {
  sonicSample in[257];
  sonicStream s=sonicCreateStream(22050,1);
  int pos,i,n,total=0;
  assert(s && sonicSetResamplerMode(s,mode));
  sonicSetSpeed(s,1.15f); sonicSetQuality(s,0);
  for(pos=0;pos<1473;pos+=n) {
    n=1473-pos; if(n>257) n=257;
    for(i=0;i<n;++i) in[i]=(sonicSample)(.6*sin(2*PI*350*(pos+i)/22050.+.37));
    assert(sonicWriteNativeToStream(s,in,n)); total+=readAll(s);
  }
  assert(sonicGetPendingInputFrames(s)==0 && sonicGetPendingResamplerFrames(s)==0);
  assert(sonicGetRemainingOutputFrames(s)==0 && total<=(int)floor(1473/(double)1.15f+.5));
  assert(sonicFlushStream(s) && sonicSamplesAvailable(s)==0);
  sonicDestroyStream(s);
}

/* With a changing FIR clock and unstretched input, the exact future output
   query is intentionally unknown. A speed setter without subsequent input
   must not relabel already queued time during flush. */
static int variable_tail(int mode,float finalSpeed,sonicSample *out) {
  sonicStream s=sonicCreateStream(48000,1);
  sonicSample in[500];
  int i,n;
  assert(s && sonicSetResamplerMode(s,mode));
  sonicSetSpeed(s,1.5f);
  for(i=0;i<500;++i) in[i]=(sonicSample)(.5*cos(i*.083));
  assert(sonicWriteNativeToStream(s,in,500));
  assert(sonicGetPendingInputFrames(s)==500 && sonicSamplesAvailable(s)==0);
  assert(sonicGetTimeStretchLookahead(s)==2*(48000/SONIC_MIN_PITCH));
  sonicSetSpeed(s,finalSpeed);
  sonicSetRate(s,1.25f);
  assert(sonicGetRemainingOutputFrames(s)==-1);
  assert(sonicFlushStream(s));
  n=sonicReadNativeFromStream(s,out,1024);
  assert(n>0 && sonicSamplesAvailable(s)==0);
  sonicDestroyStream(s);
  return n;
}

/* Startup latency in original input frames depends on analysis and FIR
   scheduling, not merely a sum of the two lookahead numbers. */
static void startup(int mode,float speed,float pitch,float rate) {
  sonicStream s=sonicCreateStream(48000,1);
  int i,stretch,fir;
  assert(s && sonicSetResamplerMode(s,mode));
  sonicSetSpeed(s,speed);sonicSetPitch(s,pitch);sonicSetRate(s,rate);
  stretch=sonicGetTimeStretchLookahead(s);fir=sonicGetResamplerLookahead(s);
  for(i=0;i<16000 && sonicSamplesAvailable(s)==0;++i) {
    sonicSample x=(sonicSample)(.5*sin(2*PI*200*i/48000.));
    assert(sonicWriteNativeToStream(s,&x,1));
  }
  assert(sonicSamplesAvailable(s)>0);
  if(stretch==0) assert(i==(fir?fir+1:1));
  else assert(i>=stretch);
  printf("startup mode=%d speed=%.2f pitch=%.2f rate=%.2f stretchWindow=%d firLookahead=%d firstInputFrames=%d first_ms=%.6f\n",mode,speed,pitch,rate,stretch,fir,i,1000.*i/48000.);
  sonicDestroyStream(s);
}

int main(void) {
  int mode,b,p;
  sonicSample a[1024],c[1024];
  assert(sonicGetRemainingOutputFrames(NULL)==-1);
  assert(sonicGetPendingInputFrames(NULL)==0);
  assert(sonicGetTimeStretchLookahead(NULL)==0);
  for(mode=0;mode<=2;++mode) {
    for(p=0;p<2;++p) for(b=0;b<2;++b) {
      tempo(mode,p,1.f,b);
      tempo(mode,p,1.25f,b);
      tempo(mode,p,2.f,b);
    }
    clock_carry(mode,1.f);
    clock_carry(mode,1.25f);
    clock_carry(mode,2.f);
    empty_tail(mode);
    dc_tail(mode);
    fixed_empty_tail(mode);
    {
      int n=variable_tail(mode,.5f,a);
      assert(n==267 && n==variable_tail(mode,3.f,c));
      assert(memcmp(a,c,(size_t)n*sizeof(*a))==0);
      printf("varying FIR tail mode=%d final-speed invariant=%d samples\n",mode,n);
    }
    startup(mode,1,1,1);
    startup(mode,1,1,2);
    startup(mode,1.5f,1,1);
    startup(mode,1.5f,1,2);
    startup(mode,1,1.25f,1);
  }
  printf("Variable-duration and timing queries (%d-bit): all tests passed.\n",SONIC_SAMPLE_BITS);
  return 0;
}
