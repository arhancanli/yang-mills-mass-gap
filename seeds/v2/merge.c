/* Haar sampling on 2^3: sizes M(S) = <W, (1_S x K_rest) W>: two copies of the links, the links of S identified, the others coupled by w(U U'^-1).
   S = one layer (x,y links at z=0), all x and y links, nothing (this is Z(2^3 x I)), everything (int W^2).  usage: merge b samples seed */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
typedef struct {double a,b,c,d;} Q; static uint64_t s[4]; static inline uint64_t rl(uint64_t x,int k){return x<<k|x>>(64-k);}
static inline uint64_t nx(void){uint64_t r=rl(s[0]+s[3],23)+s[0],t=s[1]<<17;s[2]^=s[0];s[3]^=s[1];s[1]^=s[2];s[0]^=s[3];s[2]^=t;s[3]=rl(s[3],45);return r;}
static inline double u1(void){return (nx()>>11)*0x1.0p-52-1.0;}
static Q rnd(void){double x,y,z,w,p,q;do{x=u1();y=u1();p=x*x+y*y;}while(p>=1);do{z=u1();w=u1();q=z*z+w*w;}while(q>=1||q==0);double f=sqrt((1-p)/q);Q r={x,y,z*f,w*f};return r;}
static inline Q m(Q x,Q y){Q r={x.a*y.a-x.b*y.b-x.c*y.c-x.d*y.d,x.a*y.b+x.b*y.a+x.c*y.d-x.d*y.c,x.a*y.c-x.b*y.d+x.c*y.a+x.d*y.b,x.a*y.d+x.b*y.c-x.c*y.b+x.d*y.a};return r;}
static inline double dot(Q x,Q y){return x.a*y.a+x.b*y.b+x.c*y.c+x.d*y.d;}
static double plaq(Q U[8][3]){double w=0;for(int o=0;o<3;o++){int a=o==2?1:0,d=o==0?1:2;for(int i=0;i<8;i++){Q x=m(U[i][a],U[i^1<<a][d]),y=m(U[i][d],U[i^1<<d][a]);w+=dot(x,y);}}return w;}
int main(int c,char**v){double b=atof(v[1]);long N=atol(v[2]);uint64_t z=atol(v[3]);for(int i=0;i<4;i++){z+=0x9e3779b97f4a7c15ULL;uint64_t t=z;t=(t^t>>30)*0xbf58476d1ce4e5b9ULL;t=(t^t>>27)*0x94d049bb133111ebULL;s[i]=t^t>>31;}
  double i1=0,t=b/2;for(int k=0;k<40;k++){i1+=t;t*=b*b/4/((k+1.0)*(k+2.0));}double lc=log(2*i1/b);double S[5]={0},R[5]={0};
  for(long n=0;n<N;n++){Q U[8][3],X[8][3];for(int i=0;i<8;i++)for(int k=0;k<3;k++){U[i][k]=rnd();}
    double p=plaq(U);double e[5];e[0]=2*(b*p-24*lc);
    for(int g=1;g<4;g++){double q=0;int cnt=0;for(int i=0;i<8;i++)for(int k=0;k<3;k++){int in=g==1?(k<2&&!(i>>2)):g==2?k<2:0;if(in)X[i][k]=U[i][k];else{X[i][k]=rnd();q+=dot(X[i][k],U[i][k]);cnt++;}}e[g]=b*(p+plaq(X)+q)-(48+cnt)*lc;}
    e[4]=b*p-24*lc;for(int g=0;g<5;g++){double x=exp(e[g]);S[g]+=x;R[g]+=x*x;}}
  const char*nm[5]={"everything (G)","one layer","all x,y links","nothing (Z(2^3 x I))","Z(2^3)"};printf("b = %g\n",b);for(int g=0;g<5;g++){double a=S[g]/N;printf("  %-22s %.4f (%.4f)\n",nm[g],a,sqrt((R[g]/N-a*a)/N));}return 0;}
