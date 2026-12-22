/* 2D O(4) model, weight exp(b sum s.s'), Swendsen-Wang with random reflections r.
   mode W T b sec      : T x 2T torus (time T). W = 1 - Z_r(T,2T)/Z(T,2T), Z_r = reflection s -> s-2(r.s)r across the time seam.
                         Z_r/Z = Prob(no Fortuin-Kasteleyn cluster winds in time an odd number of times).
   mode P T b sec [e1 e2]: P(T;b) = 2 log Z(T,2T) - log Z(2T,2T) = b int_0^1 <S - C>_l dl on 2T x 2T sites;
                         S = links closing two T x 2T tori, strength (1-l) b; C = links gluing them, strength l b.
   build: cc -O3 -o mc_o4 mc_o4.c -lm */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#include <time.h>
static uint64_t S0,S1,S2,S3;
static inline uint64_t rotl(uint64_t x,int k){return (x<<k)|(x>>(64-k));}
static inline uint64_t nxt(void){uint64_t r=S0+S3,t=S1<<17;S2^=S0;S3^=S1;S1^=S2;S0^=S3;S2^=t;S3=rotl(S3,45);return r;}
static inline float uf(void){return (float)(nxt()>>40)*(1.0f/16777216.0f);}
static void seed(uint64_t z){uint64_t*p[4]={&S0,&S1,&S2,&S3};for(int i=0;i<4;i++){z+=0x9e3779b97f4a7c15ULL;uint64_t x=z;x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;x=(x^(x>>27))*0x94d049bb133111ebULL;*p[i]=x^(x>>31);}}
static double gauss(void){double u=(nxt()>>11)*0x1p-53,v=(nxt()>>11)*0x1p-53;return sqrt(-2*log(u+1e-300))*cos(6.283185307179586*v);}
static double now(void){struct timespec t;clock_gettime(CLOCK_PROCESS_CPUTIME_ID,&t);return t.tv_sec+1e-9*t.tv_nsec;}
static int V,NB; static float (*s)[4],*pr; static int *bi,*bj,*pa; static float *bs; static uint8_t *bp,*pp,*fl;
static inline int find(int i,int*par){int p=0,r=i;while(pa[r]!=r){p^=pp[r];r=pa[r];}
  int q=p;while(pa[i]!=r&&i!=r){int n=pa[i],o=pp[i];pa[i]=r;pp[i]=q;q^=o;i=n;}*par=p;return r;}
static int sweep(void){double g[4],n=0;for(int k=0;k<4;k++){g[k]=gauss();n+=g[k]*g[k];}n=1/sqrt(n);float r[4];for(int k=0;k<4;k++)r[k]=g[k]*n;
  for(int i=0;i<V;i++){pr[i]=r[0]*s[i][0]+r[1]*s[i][1]+r[2]*s[i][2]+r[3]*s[i][3];pa[i]=i;pp[i]=0;}
  int odd=0;
  for(int e=0;e<NB;e++){float x=2*bs[e]*pr[bi[e]]*pr[bj[e]];if(x<=0)continue;float u=uf();if(u>=x)continue;if(u>=1-expf(-x))continue;
    int p1,p2,a=find(bi[e],&p1),b=find(bj[e],&p2);int c=p1^p2^bp[e];if(a==b){odd|=c;}else{if(a<b){pa[b]=a;pp[b]=c;}else{pa[a]=b;pp[a]=c;}}}
  uint64_t w=0;int nb=0;for(int i=0;i<V;i++)if(pa[i]==i){if(!nb){w=nxt();nb=64;}fl[i]=w&1;w>>=1;nb--;}
  for(int i=0;i<V;i++){int q,a=find(i,&q);if(fl[a]){float c=2*pr[i];for(int k=0;k<4;k++)s[i][k]-=c*r[k];}}
  return odd;}
static void renorm(void){for(int i=0;i<V;i++){float n=0;for(int k=0;k<4;k++)n+=s[i][k]*s[i][k];n=1/sqrtf(n);for(int k=0;k<4;k++)s[i][k]*=n;}}
static void alloc(int v,int nb){V=v;NB=0;s=malloc(16*v);pr=malloc(4*v);pa=malloc(4*v);pp=malloc(v);fl=malloc(v);bi=malloc(4*nb);bj=malloc(4*nb);bs=malloc(4*nb);bp=malloc(nb);
  for(int i=0;i<v;i++){s[i][0]=1;s[i][1]=s[i][2]=s[i][3]=0;}}
static void add(int i,int j,double b,int p){bi[NB]=i;bj[NB]=j;bs[NB]=b;bp[NB]=p;NB++;}
#define NBIN 32
int main(int c,char**v){if(c<5)return 1;int T=atoi(v[2]);double b=atof(v[3]),sec=atof(v[4]);seed(1234567+1000003ULL*T+(uint64_t)(b*1e6)*7919+(v[1][0]=='P'?77:0)+(c>7?atoi(v[7]):0));
  int X=2*T;
  if(v[1][0]=='W'){alloc(T*X,2*T*X);for(int t=0;t<T;t++)for(int x=0;x<X;x++){int i=t*X+x;add(i,t*X+(x+1)%X,b,0);add(i,((t+1)%T)*X+x,b,t==T-1);}
    double t0=now();long n=0;while(now()-t0<0.08*sec)for(int k=0;k<8;k++)sweep();
    long bl=8;double B[4096];int nb=0;double a=0;long m=0;
    while(now()-t0<sec){a+=sweep();m++;n++;if(!(n&63))renorm();if(m==bl){B[nb++]=a/m;a=0;m=0;if(nb==4096){for(int k=0;k<2048;k++)B[k]=(B[2*k]+B[2*k+1])/2;nb=2048;bl*=2;}}}
    int g=nb/NBIN;double M=0,E=0,Q[NBIN];for(int k=0;k<NBIN;k++){Q[k]=0;for(int j=0;j<g;j++)Q[k]+=B[k*g+j]/g;M+=Q[k]/NBIN;}for(int k=0;k<NBIN;k++)E+=(Q[k]-M)*(Q[k]-M);
    printf("W T=%d b=%.4f W=%.6f err=%.6f n=%ld\n",T,b,M,sqrt(E/NBIN/(NBIN-1)),n);return 0;}
  int Y=2*T;alloc(Y*X,3*Y*X);int first=0;
  for(int t=0;t<Y;t++)for(int x=0;x<X;x++)add(t*X+x,t*X+(x+1)%X,b,0);
  for(int t=0;t<Y;t++)if(t%T!=T-1)for(int x=0;x<X;x++)add(t*X+x,(t+1)*X+x,b,0);
  first=NB;for(int h=0;h<2;h++)for(int x=0;x<X;x++)add((h*T+T-1)*X+x,(h*T)*X+x,0,0);
  int mid=NB;for(int h=0;h<2;h++)for(int x=0;x<X;x++)add((h*T+T-1)*X+x,((h*T+T)%Y)*X+x,0,0);
  double e1=c>5?atof(v[5]):0.03,e2=c>6?atof(v[6]):0.15,ed[7]={0,e1,e2,.5,1-e2,1-e1,1};
  double gx[6]={-.932469514203152,-.661209386466265,-.238619186083197,.238619186083197,.661209386466265,.932469514203152},gw[6]={.171324492379170,.360761573048139,.467913934572691,.467913934572691,.360761573048139,.171324492379170};
  double P=0,E=0;long n=0;double nor=0;for(int p=0;p<6;p++)for(int q=0;q<6;q++)nor+=(ed[p+1]-ed[p])/2*gw[q]+0.004;
  for(int p=0;p<6;p++)for(int q=0;q<6;q++){double h=(ed[p+1]-ed[p])/2,l=ed[p]+h*(1+gx[q]),w=h*gw[q],ts=sec*(w+0.004)/nor;
    for(int e=first;e<mid;e++)bs[e]=(1-l)*b;for(int e=mid;e<NB;e++)bs[e]=l*b;
    double t0=now();while(now()-t0<0.1*ts)for(int k=0;k<8;k++)sweep();
    double B[NBIN];double tb=0.9*ts/NBIN,M=0,D=0;double t1=now();
    for(int k=0;k<NBIN;k++){double a=0;long m=0;do{for(int z=0;z<4;z++){sweep();double A=0;for(int e=first;e<mid;e++){float*x=s[bi[e]],*y=s[bj[e]];A+=x[0]*y[0]+x[1]*y[1]+x[2]*y[2]+x[3]*y[3];}
        for(int e=mid;e<NB;e++){float*x=s[bi[e]],*y=s[bj[e]];A-=x[0]*y[0]+x[1]*y[1]+x[2]*y[2]+x[3]*y[3];}a+=A;m++;}n+=4;}while(now()-t1<tb*(k+1));B[k]=b*a/m;M+=B[k]/NBIN;renorm();}
    for(int k=0;k<NBIN;k++)D+=(B[k]-M)*(B[k]-M);P+=w*M;E+=w*w*D/NBIN/(NBIN-1);}
  printf("P T=%d b=%.4f P=%.5f err=%.5f n=%ld\n",T,b,P,sqrt(E),n);return 0;}
