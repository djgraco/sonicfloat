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

static double default_cutoff(double rate, int mode) {
  return mode==SONIC_RESAMPLER_HQ?.975/(rate>1?rate:1):(rate>1?.9/rate:1);
}

static double reference_cutoff(const sonicSample *in, int length, double t,
                               double rate, int mode, int channel, double cutoff) {
  double scale=rate>1?rate:1;
  double radius=(mode==SONIC_RESAMPLER_HQ?192:32)*scale;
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

static double reference(const sonicSample *in, int length, double t,
                        double rate, int mode, int channel) {
  return reference_cutoff(in,length,t,rate,mode,channel,default_cutoff(rate,mode));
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

/* Independent absolute-center model with cutoff release. The emitted-frame
   count, FIR radius, pending frames and forecast must not move at all. */
#define RELEASE 256
#define RELEASE_N 5124
static void release_smoothing(int mode,int viaPitch) {
  const int blocks[]={2048,41,180,77,9,119,1200,100,950,400};
  const float rates[]={2,1,1,1.5f,1.5f,.75f,.75f,4,1,1};
  sonicSample *in=(sonicSample *)malloc(RELEASE_N*CHANNELS*sizeof(*in));
  sonicSample *out=(sonicSample *)malloc(CAPACITY*CHANNELS*sizeof(*out));
  sonicStream a=sonicCreateStream(48000,CHANNELS), b=sonicCreateStream(48000,CHANNELS);
  int i,j,k,used=0,consumed=0,total=0,progress=RELEASE;
  double center=0,previous=0,target=0,start=0,maxError=0;
  assert(in && out && a && b);
  assert(sonicSetResamplerMode(a,mode) && sonicSetResamplerMode(b,mode));
  assert(sonicSetResamplerHistoryFrames(a,2048) && sonicSetResamplerHistoryFrames(b,2048));
  assert(sonicSetResamplerSmoothingFrames(b,RELEASE));
  for(i=0;i<RELEASE_N;++i) {
    in[i*CHANNELS]=(sonicSample).25;
    in[i*CHANNELS+1]=(sonicSample)(.21*sin(i*1.9)+.13*cos(i*.37));
  }
  for(k=0;k<=10;++k) {
    double rate=k==10?.5:rates[k], next=default_cutoff(rate,mode),t;
    int count,expected=0,end,read,forecast;
    if(viaPitch) {
      sonicSetSpeed(a,(float)rate);sonicSetPitch(a,(float)rate);
      sonicSetSpeed(b,(float)rate);sonicSetPitch(b,(float)rate);
    } else {sonicSetRate(a,(float)rate);sonicSetRate(b,(float)rate);}
    assert(sonicGetResamplerLookahead(a)==sonicGetResamplerLookahead(b));
    if(k<10) {
      assert(sonicWriteNativeToStream(a,in+used*CHANNELS,blocks[k]));
      assert(sonicWriteNativeToStream(b,in+used*CHANNELS,blocks[k]));
      used+=blocks[k];end=used-lookahead(mode,rate);
      if(end<consumed) end=consumed;
      assert(sonicGetPendingResamplerFrames(a)==sonicGetPendingResamplerFrames(b));
      assert(sonicGetPendingResamplerFrames(b)==used-end);
    } else {
      assert(used==RELEASE_N);
      forecast=sonicGetRemainingOutputFrames(b);
      assert(forecast==sonicGetRemainingOutputFrames(a) && forecast>=0);
      assert(sonicFlushStream(a) && sonicFlushStream(b));
      assert(sonicSamplesAvailable(b)==forecast);end=used;
    }
    count=sonicSamplesAvailable(a);assert(count==sonicSamplesAvailable(b));
    assert(count<CAPACITY-total);
    assert(sonicReadNativeFromStream(a,out,CAPACITY)==count);
    read=sonicReadNativeFromStream(b,out,CAPACITY);assert(read==count);
    t=center;
    while(center<end) {++expected;center+=rate;}
    assert(expected==count);
    if(next!=target && count) {
      target=next;start=previous;
      if(start==0 || target<=start) {previous=target;progress=RELEASE;}
      else progress=0;
    }
    for(j=0;j<count;++j,t+=rate) {
      if(progress<RELEASE) {
        double u=(double)++progress/RELEASE;
        previous=start+(target-start)*(3*u*u-2*u*u*u);
      } else previous=target;
      assert(previous<=target+1e-14);
      if(t-lookahead(mode,rate)>=0 && t+lookahead(mode,rate)<used)
        assert(fabs((double)out[j*CHANNELS]-.25)<1e-12);
      if(j<12 || j==count-1 || j%61==0) {
        double want=reference_cutoff(in,used,t,rate,mode,1,previous);
        double error=fabs((double)out[j*CHANNELS+1]-want);
        if(error>maxError) maxError=error;
        assert(error<(SONIC_SAMPLE_BITS==32?5e-8:3e-9));
      }
    }
    total+=count;consumed=end;
  }
  assert(sonicGetPendingResamplerFrames(b)==0 && sonicGetRemainingOutputFrames(b)==0);
  assert(sonicFlushStream(b) && sonicSamplesAvailable(b)==0);
  assert(sonicGetResamplerSmoothingFrames(b)==RELEASE);
  /* Reset/format after a release must not ramp a fresh, fixed-ratio segment. */
  sonicResetStream(a);sonicResetStream(b);
  assert(sonicSetStreamFormat(a,48000,CHANNELS) && sonicSetStreamFormat(b,48000,CHANNELS));
  assert(sonicGetResamplerSmoothingFrames(b)==RELEASE);
  sonicSetSpeed(a,1);sonicSetPitch(a,1);sonicSetRate(a,1.5f);
  sonicSetSpeed(b,1);sonicSetPitch(b,1);sonicSetRate(b,1.5f);
  assert(sonicWriteNativeToStream(a,in,2000) && sonicWriteNativeToStream(b,in,2000));
  assert(sonicFlushStream(a) && sonicFlushStream(b));
  i=sonicReadNativeFromStream(a,out,CAPACITY);
  assert(i<=RELEASE_N && i==sonicReadNativeFromStream(b,in,RELEASE_N));
  assert(memcmp(out,in,(size_t)i*CHANNELS*sizeof(*in))==0);
  printf("Cutoff release mode=%d via=%s count=%d reference_error=%.9g\n",
         mode,viaPitch?"pitch+speed":"rate",total,maxError);
  sonicDestroyStream(a);sonicDestroyStream(b);free(in);free(out);
}

/* Stage 9: a large write can reuse exact FIR weights while one-frame
   writes mostly exercise the uncached path. Carry a non-binary phase
   into both integer and half-integer steps and cross a cutoff release. */
static int render_exact_phases(int mode, int smoothing, int block,
                               const sonicSample *in, sonicSample *out) {
  const int segments[]={1300,1800,1200,900};
  const float rates[]={1.19f,2,.5f,1.5f};
  sonicStream s=sonicCreateStream(48000,CHANNELS);
  int pos=0, total=0, seg;
  assert(s && sonicSetResamplerMode(s,mode));
  assert(sonicSetResamplerHistoryFrames(s,4096));
  assert(sonicSetResamplerSmoothingFrames(s,smoothing));
  for(seg=0;seg<4;++seg) {
    int remain=segments[seg];
    sonicSetRate(s,rates[seg]);
    while(remain>0) {
      int n=remain<block?remain:block;
      int count;
      assert(sonicWriteNativeToStream(s,in+pos*CHANNELS,n));
      pos+=n;remain-=n;
      count=sonicSamplesAvailable(s);
      assert(count<=CAPACITY-total);
      assert(sonicReadNativeFromStream(s,out+total*CHANNELS,count)==count);
      total+=count;
    }
  }
  assert(sonicFlushStream(s));
  assert(sonicSamplesAvailable(s)<=CAPACITY-total);
  total+=sonicReadNativeFromStream(s,out+total*CHANNELS,CAPACITY-total);
  assert(sonicSamplesAvailable(s)==0 && sonicGetRemainingOutputFrames(s)==0);
  sonicDestroyStream(s);
  return total;
}

static void exact_phase_partition(int mode, int smoothing) {
  sonicSample *in=(sonicSample *)malloc(5200*CHANNELS*sizeof(*in));
  sonicSample *a=(sonicSample *)malloc(CAPACITY*CHANNELS*sizeof(*a));
  sonicSample *b=(sonicSample *)malloc(CAPACITY*CHANNELS*sizeof(*b));
  int i,na,nb;
  assert(in && a && b);
  for(i=0;i<5200;++i) {
    in[i*CHANNELS]=(sonicSample)(.42*sin(i*.031)+.18*cos(i*.311));
    in[i*CHANNELS+1]=(sonicSample)(.31*cos(i*.047)-.21*sin(i*.173));
  }
  na=render_exact_phases(mode,smoothing,4096,in,a);
  nb=render_exact_phases(mode,smoothing,1,in,b);
  assert(na==nb && memcmp(a,b,(size_t)na*CHANNELS*sizeof(*a))==0);
  printf("Exact FIR phase partition mode=%d smoothing=%d count=%d\n",mode,smoothing,na);
  free(in);free(a);free(b);
}

static void api(void) {
  sonicStream s=sonicCreateStream(48000,1);
  sonicSample in=(sonicSample).25,out;
  assert(s && sonicGetResamplerHistoryFrames(s)==0);
  assert(sonicGetResamplerSmoothingFrames(s)==0);
  assert(sonicGetResamplerSmoothingFrames(NULL)==0);
  assert(!sonicSetResamplerSmoothingFrames(NULL,1));
  assert(!sonicSetResamplerSmoothingFrames(s,-1));
  assert(!sonicSetResamplerSmoothingFrames(s,SONIC_MAX_RESAMPLER_SMOOTHING_FRAMES+1));
  assert(sonicSetResamplerSmoothingFrames(s,SONIC_MAX_RESAMPLER_SMOOTHING_FRAMES));
  assert(sonicSetResamplerSmoothingFrames(s,100));
  assert(!sonicSetResamplerHistoryFrames(NULL,1));
  assert(!sonicSetResamplerHistoryFrames(s,-1));
  assert(!sonicSetResamplerHistoryFrames(s,SONIC_MAX_RESAMPLER_HISTORY_FRAMES+1));
  assert(sonicSetResamplerMode(s,SONIC_RESAMPLER_HQ));
  assert(sonicSetResamplerHistoryFrames(s,200));
  assert(sonicWriteNativeToStream(s,&in,1));
  assert(sonicGetPendingResamplerFrames(s)==0 && sonicGetResamplerLookahead(s)==0);
  assert(!sonicSetResamplerHistoryFrames(s,201));
  assert(!sonicSetResamplerSmoothingFrames(s,101));
  assert(sonicSetResamplerSmoothingFrames(s,100));
  assert(sonicSetResamplerHistoryFrames(s,200));
  assert(sonicReadNativeFromStream(s,&out,1)==1 && out==in);
  assert(sonicFlushStream(s) && sonicSamplesAvailable(s)==0);
  assert(sonicSetResamplerHistoryFrames(s,201));
  assert(sonicGetResamplerSmoothingFrames(s)==100);
  assert(sonicSetResamplerSmoothingFrames(s,101));
  sonicDestroyStream(s);
}

int main(void) {
  int mode;
  api();
  for(mode=0;mode<=2;++mode) {
    clock_and_history(mode,0);
    clock_and_history(mode,1);
    flush_debt(mode);
    if(mode!=SONIC_RESAMPLER_LEGACY) {
      release_smoothing(mode,0);release_smoothing(mode,1);
      exact_phase_partition(mode,0);exact_phase_partition(mode,240);
    }
  }
  printf("Dynamic resampler (%d-bit): all tests passed.\n",SONIC_SAMPLE_BITS);
  return 0;
}
