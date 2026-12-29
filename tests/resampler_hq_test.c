/* SonicFloat centered HQ Kaiser resampler regression (Apache-2.0). */
#include "sonic.h"
#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define PI 3.14159265358979323846264338327950288
#define CHANNELS 2

/* Direct I0 power series, independent of production's sampled cubic window. */
static double i0(double x) {
  double term=1.0, sum=1.0, v=x*x/4.0;
  int k;
  for(k=1;k<40;++k) {
    term*=v/(k*k);
    sum+=term;
    if(term<1e-17*sum) break;
  }
  return sum;
}

static double reference(const sonicSample *in, int length, double t,
                        double rate, int channel) {
  double scale = rate > 1.0 ? rate : 1.0;
  double radius = 192.0 * scale, cutoff = .975 / scale;
  double norm = i0(14);
  int i, start = (int)ceil(t-radius), end = (int)floor(t+radius);
  double sum = 0.0, out = 0.0;
  for (i = start; i <= end; ++i) {
    double x = i-t, z=PI*cutoff*x;
    double u=x/radius, v=1-u*u;
    double w=(fabs(z)<1e-8 ? 1.0 : sin(z)/z) * i0(14*sqrt(v>0?v:0))/norm;
    sum += w;
    if (i>=0 && i<length) out += w*in[i*CHANNELS+channel];
  }
  return out/sum;
}

static int render(const sonicSample *in, int n, float pitch, float rate,
                  int block, int quality, sonicSample *out, int capacity) {
  int k, total=0;
  sonicStream s=sonicCreateStream(44100,CHANNELS);
  assert(s);
  assert(sonicGetResamplerMode(s)==SONIC_RESAMPLER_LEGACY);
  assert(sonicSetResamplerMode(s,SONIC_RESAMPLER_HQ));
  assert(sonicGetResamplerMode(s)==SONIC_RESAMPLER_HQ);
  sonicSetSpeed(s,pitch);
  sonicSetPitch(s,pitch);
  sonicSetRate(s,rate);
  sonicSetQuality(s,quality);
  for (k=0;k<n;k+=block) {
    int count=n-k<block?n-k:block;
    assert(sonicWriteNativeToStream(s,in+k*CHANNELS,count));
    assert(!sonicSetResamplerMode(s,SONIC_RESAMPLER_LEGACY));
    assert(sonicSetResamplerMode(s,SONIC_RESAMPLER_HQ));
    total+=sonicReadNativeFromStream(s,out+total*CHANNELS,capacity-total);
  }
  assert(sonicFlushStream(s));
  assert(sonicSetResamplerMode(s,SONIC_RESAMPLER_HANN));
  assert(sonicSetResamplerMode(s,SONIC_RESAMPLER_LEGACY));
  total+=sonicReadNativeFromStream(s,out+total*CHANNELS,capacity-total);
  assert(sonicSamplesAvailable(s)==0);
  assert(sonicFlushStream(s));
  assert(sonicSamplesAvailable(s)==0);
  sonicDestroyStream(s);
  return total;
}

static void check(float pitch,float rate,int n) {
  double rr=(double)pitch*rate;
  /* Independent direct evaluation at the Q16.48 phase clock. */
  double step=floor(rr*281474976710656.0+.5)/281474976710656.0;
  int count=(int)floor(n/rr+.5),i,j;
  int capacity=count+2;
  sonicSample *in=(sonicSample *)malloc((size_t)n*CHANNELS*sizeof(*in));
  sonicSample *a=(sonicSample *)malloc((size_t)capacity*CHANNELS*sizeof(*a));
  sonicSample *b=(sonicSample *)malloc((size_t)capacity*CHANNELS*sizeof(*b));
  assert(in && a && b);
  for (i=0;i<n;++i) {
    in[i*CHANNELS]=(sonicSample)(1.25*sin(i*.137)+.2*cos(i*1.87));
    in[i*CHANNELS+1]=(sonicSample)(1e-10*cos(i*.7));
  }
  assert(render(in,n,pitch,rate,17,0,a,capacity)==count);
  assert(render(in,n,pitch,rate,513,1,b,capacity)==count);
  assert(memcmp(a,b,(size_t)count*CHANNELS*sizeof(*a))==0);
  for (i=0;i<count;++i) for(j=0;j<CHANNELS;++j) {
    double expected=rr==1.0?in[i*CHANNELS+j]:reference(in,n,i*step,rr,j);
    double tolerance=SONIC_SAMPLE_BITS==32?2e-7:2e-9;
    if(j) tolerance*=1e-10;
    assert(fabs((double)a[i*CHANNELS+j]-expected)<=tolerance);
  }
  free(in);free(a);free(b);
}

static void api_and_stream(void) {
  sonicStream s=sonicCreateStream(48000,1);
  sonicSample x=(sonicSample).25, out[2];
  int i;
  assert(s && !sonicSetResamplerMode(s,-1) && !sonicSetResamplerMode(s,3));
  assert(!sonicSetResamplerMode(NULL,SONIC_RESAMPLER_HQ));
  assert(sonicSetResamplerMode(s,SONIC_RESAMPLER_HQ));
  /* Unity is a true immediate, bit-identical bypass. */
  assert(sonicWriteNativeToStream(s,&x,1));
  assert(sonicReadNativeFromStream(s,out,1)==1 && out[0]==x);
  assert(!sonicSetResamplerMode(s,SONIC_RESAMPLER_LEGACY));
  assert(!sonicSetResamplerMode(s,SONIC_RESAMPLER_HANN));
  sonicResetStream(s);
  assert(sonicGetResamplerMode(s)==SONIC_RESAMPLER_HQ);
  assert(sonicSetStreamFormat(s,44100,1));
  assert(sonicGetResamplerMode(s)==SONIC_RESAMPLER_HQ);
  sonicSetRate(s,2);
  for(i=0;i<384;i++) {
    assert(sonicWriteNativeToStream(s,&x,1));
    assert(sonicSamplesAvailable(s)==0);
  }
  assert(sonicWriteNativeToStream(s,&x,1));
  assert(sonicSamplesAvailable(s)==1);
  /* Active parameter changes, including return to unity, must not stall,
     corrupt state or strand the pitch buffer. Timing for automation is
     deliberately not a fixed-duration guarantee. */
  sonicSetRate(s,8);
  for(i=0;i<400;i++) assert(sonicWriteNativeToStream(s,&x,1));
  sonicSetRate(s,1);
  for(i=0;i<200;i++) assert(sonicWriteNativeToStream(s,&x,1));
  assert(sonicFlushStream(s));
  assert(sonicSetResamplerMode(s,SONIC_RESAMPLER_LEGACY));
  sonicResetStream(s);
  assert(sonicSamplesAvailable(s)==0);
  sonicDestroyStream(s);
}

/* The passband and stopband checks use coherent interior tones at 48 kHz,
   r=2. At 95% of lower Nyquist retain amplitude; at 102% reject the alias.
   A conservative -120 dB bound accommodates both native precisions. */
static void spectral(void) {
  int n=9024, count=n/2, i, mode;
  sonicSample *in=(sonicSample *)malloc((size_t)n*CHANNELS*sizeof(*in));
  sonicSample *out=(sonicSample *)malloc((size_t)(count+2)*CHANNELS*sizeof(*out));
  assert(in && out);
  for(mode=0;mode<2;++mode) {
    double f=mode==0?11400./48000:12240./48000;
    double sum=0.0, gain;
    for(i=0;i<n;++i) {
      in[2*i]=(sonicSample)(.5*sin(2*PI*f*i+.37));
      in[2*i+1]=0;
    }
    assert(render(in,n,1,2,509,0,out,count+2)==count);
    for(i=256;i<4256;++i) {
      double a=out[2*i];
      sum+=a*a;
      assert(out[2*i+1]==0);
    }
    gain=sqrt(sum/4000)/(.5/sqrt(2.0));
    if(mode==0) assert(fabs(gain-1.0)<1e-5);
    else assert(gain<1e-6);
  }
  free(in);free(out);
}

int main(void) {
  api_and_stream();
  spectral();
  check(1,1,1); check(1,1,1031);
  check(1,.5f,31); check(1,.5f,1099);
  check(1,.917004f,1031); check(1,1.02f,1031);
  check(1,2,7); check(1,2,1031);
  check(1,8,1031); check(1,20,1031);
  check(.5f,2,1031); check(2,2,1031);
  check(.05f,.05f,5); check(20,20,2201);
  printf("HQ Kaiser resampler (%d-bit): reference, pass/stopband, streaming, duration and API passed.\n",SONIC_SAMPLE_BITS);
  return 0;
}
