/* Referee: quaternions, xoshiro generator, heat bath (from scratch). */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
typedef struct {double a,b,c,d;} Q;
static inline Q mul(Q p,Q q){Q r={p.a*q.a-p.b*q.b-p.c*q.c-p.d*q.d,p.a*q.b+p.b*q.a+p.c*q.d-p.d*q.c,p.a*q.c-p.b*q.d+p.c*q.a+p.d*q.b,p.a*q.d+p.b*q.c-p.c*q.b+p.d*q.a};return r;}
static inline Q inv(Q p){Q r={p.a,-p.b,-p.c,-p.d};return r;}
static inline double tr(Q p){return 2*p.a;}
static uint64_t S[4];static inline uint64_t rl(uint64_t x,int k){return x<<k|x>>(64-k);}
static inline double rnd(void){uint64_t r=S[0]+S[3],t=S[1]<<17;S[2]^=S[0];S[3]^=S[1];S[1]^=S[2];S[0]^=S[3];S[2]^=t;S[3]=rl(S[3],45);return ((r>>11)+0.5)*0x1p-53;}
static void seed(uint64_t z){for(int i=0;i<4;i++){z+=0x9E3779B97F4A7C15ULL;uint64_t y=z;y=(y^y>>30)*0xBF58476D1CE4E5B9ULL;y=(y^y>>27)*0x94D049BB133111EBULL;S[i]=y^y>>31;}for(int i=0;i<30;i++)rnd();}
static double ratio(double k){double i1=0,i2=0,t=k/2;for(int j=0;j<80;j++){i1+=t;i2+=t*k/2/(j+2);t*=k*k/4/((j+1.)*(j+2));}return i1>0?i2/i1:0;}
static double lc0(double k){double i1=0,t=.5;for(int j=0;j<80;j++){i1+=t;t*=k*k/4/((j+1.)*(j+2));}return log(2*i1);}
static Q haar(void){double x,y,z,w,p,q;do{x=2*rnd()-1;y=2*rnd()-1;p=x*x+y*y;}while(p>=1);do{z=2*rnd()-1;w=2*rnd()-1;q=z*z+w*w;}while(q>=1||q==0);double f=sqrt((1-p)/q);Q r={x,y,z*f,w*f};return r;}
/* U with density exp(Re tr (U A)/1) written as exp(k x0), A = k W, returns new link; A = sum of coupling times staples (half trace) */
static inline Q bath(Q A){double k=sqrt(A.a*A.a+A.b*A.b+A.c*A.c+A.d*A.d);if(k<1e-6)return haar();Q W={A.a/k,-A.b/k,-A.c/k,-A.d/k};double x0,lo=exp(-2*k);
  do{x0=1+log(lo+(1-lo)*rnd())/k;}while(rnd()>sqrt(fmax(0,1-x0*x0)));double r=sqrt(fmax(0,1-x0*x0)),z=2*rnd()-1,s=sqrt(1-z*z),x,y,q;do{x=2*rnd()-1;y=2*rnd()-1;q=x*x+y*y;}while(q>=1||q==0);q=1/sqrt(q);
  Q g={x0,r*s*x*q,r*s*y*q,r*z};return mul(g,W);}
