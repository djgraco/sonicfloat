/* SonicFloat dynamic resampling clock and history regression (Apache-2.0). */
#include "sonic.h"
#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define PI 3.14159265358979323846264338327950288
#define CAPACITY 180000
#define CHANNELS 2
#define N 8063

/* Independent direct window evaluation; no production table or recurrence. */
static double i0(double x) {
  double term=1, sum=1, v=x*x/4;
  int k;
  for(k=1;k<40;++k) {
    term*=v/(k*k);
    sum+=term;
    if(term<1e-17*sum) break;
  }
  return sum;
}

static double reference(const sonicSample *in, int length, double t,
                        double rate, int mode, int channel) {
  double scale=rate>1?rate:1;
  double radius=(mode==SONIC_RESAMPLER_HQ?192:32)*scale;
  double cutoff=mode==SONIC_RESAMPLER_HQ?.975/scale:(rate>1?.9/rate:1);
  double norm=i0(14), sum=0, out=0;
  int k;
  for(k=(int)ceil(t-radius);k<=(int)floor(t+radius);++k) {
    double x=k-t, u=x/radius, v=1-u*u, z=PI*cutoff*x;
    double window=mode==SONIC_RESAMPLER_HQ?i0(14*sqrt(v>0?v:0))/norm:
                     .5*(1+cos(PI*u));
    double w=(fabs(z)<1e-8?1:sin(z)/z)*window;
    sum+=w;
    if(k>=0 && k<length) out+=w*in[k*CHANNELS+channel];
  }
  return out/sum;
}

static int lookahead(int mode, double rate) {
  return mode==SONIC_RESAMPLER_LEGACY?12:
    (int)ceil((mode==SONIC_RESAMPLER_HQ?192:32)*(rate>1?rate:1));
}

/* Absolute sample-center clock independent of implementation's relative Q48
   cursor. Binary-exact rates permit exact double arithmetic for this test.
   Changes occur before each write; pending frames use the new rate. */
static void clock_and_history(int mode, int viaPitch) {
  const int blocks[]={1800,127,701,19,2500,67,500,89,2260};
  const float rates[]={1,.75f,8,2.5f,1,20,.0625f,16,.125f};
  sonicSample *in=(sonicSample *)malloc(N*CHANNELS*sizeof(*in));
  sonicSample *out=(sonicSample *)malloc(CAPACITY*CHANNELS*sizeof(*out));
  sonicStream s=sonicCreateStream(48000,CHANNELS);
  int i,j,k,used=0,consumed=0,total=0,active=0;
  double center=0,maxError=0,maxDC=0;
  assert(in && out && s);
  assert(sonicSetResamplerMode(s,mode));
  assert(sonicSetResamplerHistoryFrames(s,4096));
  for(i=0;i<N;++i) {
    in[i*CHANNELS]=(sonicSample).25;
    in[i*CHANNELS+1]=(sonicSample)(.21*sin(i*.011)+.13*cos(i*.37));
  }
  for(k=0;k<9;++k) {
    double rate=rates[k];
    int end,expected=0,read,initial;
    if(viaPitch) {
      sonicSetSpeed(s,rates[k]);
      sonicSetPitch(s,rates[k]);
    } else sonicSetRate(s,rates[k]);
    assert(sonicGetResamplerLookahead(s)==(active||rate!=1?lookahead(mode,rate):0));
    assert(sonicWriteNativeToStream(s,in+used*CHANNELS,blocks[k]));
    used+=blocks[k];
    if(rate!=1) active=1;
    end=used-(active?lookahead(mode,rate):0);
    if(end<consumed) end=consumed;
    initial=total;
    while(center<end) {
      ++expected;
      center+=rate;
    }
    assert(expected<CAPACITY-total);
    read=sonicReadNativeFromStream(s,out+total*CHANNELS,CAPACITY-total);
    if(read!=expected) fprintf(stderr,"mode=%d pitch=%d segment=%d read=%d expected=%d\n",mode,viaPitch,k,read,expected);
    assert(read==expected);
    total+=read;
    assert(sonicGetPendingResamplerFrames(s)==used-end);
    if(mode!=SONIC_RESAMPLER_LEGACY) {
      double t=center-expected*rate;
      for(j=0;j<expected;++j,t+=rate) {
        double dc=out[(initial+j)*CHANNELS], error;
        if(!active || (t-lookahead(mode,rate)>=0 && t+lookahead(mode,rate)<used)) {
          error=fabs(dc-.25);
          if(error>maxDC) maxDC=error;
          assert(error<=1e-12);
        }
        if(!active) assert(out[(initial+j)*CHANNELS+1]==in[(int)t*CHANNELS+1]);
        else if(j<8 || j%107==0) {
          double want=reference(in,used,t,rate,mode,1);
          error=fabs(out[(initial+j)*CHANNELS+1]-want);
          if(error>maxError) maxError=error;
          assert(error< (SONIC_SAMPLE_BITS==32?5e-8:3e-9));
        }
      }
    }
    consumed=end;
  }
  assert(used==N);
  /* Change ratio before flush, with no pending time-stretch input. */
  if(viaPitch) {
    sonicSetSpeed(s,3.75f);
    sonicSetPitch(s,3.75f);
  } else sonicSetRate(s,3.75f);
  {
    int expected=0,read;
    double t=center;
    while(center<used) {++expected;center+=3.75;}
    assert(sonicFlushStream(s));
    read=sonicReadNativeFromStream(s,out+total*CHANNELS,CAPACITY-total);
    assert(read==expected);
    if(mode!=SONIC_RESAMPLER_LEGACY) {
      for(j=0;j<read;++j,t+=3.75) {
        double want=reference(in,used,t,3.75,mode,1);
        double error=fabs(out[(total+j)*CHANNELS+1]-want);
        if(error>maxError)maxError=error;
        assert(error<(SONIC_SAMPLE_BITS==32?5e-8:3e-9));
      }
    }
    total+=read;
  }
  assert(sonicGetPendingResamplerFrames(s)==0);
  assert(sonicFlushStream(s) && sonicSamplesAvailable(s)==0);
  assert(sonicSetResamplerHistoryFrames(s,1024));
  sonicResetStream(s);
  assert(sonicGetResamplerHistoryFrames(s)==1024);
  assert(sonicSetStreamFormat(s,44100,1));
  assert(sonicGetResamplerHistoryFrames(s)==1024);
  printf("mode=%d via=%s count=%d max_reference_error=%.9g max_interior_DC_error=%.9g\n",mode,viaPitch?"pitch+speed":"rate",total,maxError,maxDC);
  sonicDestroyStream(s);free(in);free(out);
}

/* A large decimation step can leave phase debt beyond the pending data.
   On a subsequent upsampling flush it must not generate synthetic frames. */
static void flush_debt(int mode) {
  sonicStream s=sonicCreateStream(48000,1);
  sonicSample in[397],out[9000];
  int i,n,first,consumed;
  double center;
  assert(s && sonicSetResamplerMode(s,mode));
  /* Switch to a much smaller ratio before flush, with only FIR input left. */
  for(i=0;i<397;++i) in[i]=(sonicSample).25;
  sonicSetRate(s,20);
  assert(sonicWriteNativeToStream(s,in,397));
  first=sonicReadNativeFromStream(s,out,9000);
  center=first*20.;
  consumed=397-sonicGetPendingResamplerFrames(s);
  assert(consumed>=0 && center>=consumed);
  sonicSetRate(s,.0625f);
  n=0;while(center<397){++n;center+=.0625;}
  assert(sonicFlushStream(s));
  assert(sonicReadNativeFromStream(s,out,9000)==n);
  assert(sonicSamplesAvailable(s)==0);
  sonicDestroyStream(s);
}

static void api(void) {
  sonicStream s=sonicCreateStream(48000,1);
  sonicSample in=(sonicSample).25,out;
  assert(s && sonicGetResamplerHistoryFrames(s)==0);
  assert(!sonicSetResamplerHistoryFrames(NULL,1));
  assert(!sonicSetResamplerHistoryFrames(s,-1));
  assert(!sonicSetResamplerHistoryFrames(s,SONIC_MAX_RESAMPLER_HISTORY_FRAMES+1));
  assert(sonicSetResamplerMode(s,SONIC_RESAMPLER_HQ));
  assert(sonicSetResamplerHistoryFrames(s,200));
  assert(sonicWriteNativeToStream(s,&in,1));
  assert(sonicGetPendingResamplerFrames(s)==0 && sonicGetResamplerLookahead(s)==0);
  assert(!sonicSetResamplerHistoryFrames(s,201));
  assert(sonicSetResamplerHistoryFrames(s,200));
  assert(sonicReadNativeFromStream(s,&out,1)==1 && out==in);
  assert(sonicFlushStream(s) && sonicSamplesAvailable(s)==0);
  assert(sonicSetResamplerHistoryFrames(s,201));
  sonicDestroyStream(s);
}

int main(void) {
  int mode;
  api();
  for(mode=0;mode<=2;++mode) {
    clock_and_history(mode,0);
    clock_and_history(mode,1);
    flush_debt(mode);
  }
  printf("Dynamic resampler (%d-bit): all tests passed.\n",SONIC_SAMPLE_BITS);
  return 0;
}
