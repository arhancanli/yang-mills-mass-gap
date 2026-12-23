/* 4D SU(2) lattice gauge theory on one periodic box, 8 independent copies at once (one per SIMD lane, single precision).
   weight exp( sum_p [ b_p w_p + c_p w_p^2 ] ), w_p = tr U_p/2, b_p = bE on planes that contain direction 0 (time), bM on the others; c_p likewise.
   One cycle = one heat bath sweep (Kennedy-Pendleton proposal, ONE try, link kept if it is refused: this still leaves the exact weight invariant)
   and one over-relaxation sweep; with c != 0 both proposals are corrected by accept/reject.
   Measurement inside the heat bath sweep, just before each link is renewed. Default: conditional means over that link (known Bessel ratios) for all terms
   that contain it as the common link; option raw=1: plain values. Terms that share a link: see NAMES below. Output: one line per lane and time bin, densities per site.
   Floating point, statistical errors: evidence, NOT proof.    clang -O2 -mcpu=native -ffp-contract=fast -I<dir of rc.h> -o box box.c -lm
   box n0 n1 n2 n3 bE bM cE cM twist raw planar sec nbin seed snap [cycles per bin]    snap=1: also covariances of the sums over the box, on fixed fields, every cycle (lines 'v')    NOTE: the same seed at two couplings gives correlated noise (measured, see TOLERANCE.md); use different seeds.   twist: bit i-1 = centre twist in plane (0,i);  planar=1: only plane (0,1) is switched on (2D check) */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
#include <time.h>
#include <sys/resource.h>
#include "rc.h"
#ifndef LN
#define LN 8
#endif
typedef float F __attribute__((vector_size(4*LN))); typedef int32_t I __attribute__((vector_size(4*LN))); typedef uint32_t W __attribute__((vector_size(4*LN)));
typedef struct{F w,x,y,z;} Q;
#define AI static inline __attribute__((always_inline))
AI Q mm(Q a,Q b){return (Q){a.w*b.w-a.x*b.x-a.y*b.y-a.z*b.z, a.w*b.x+a.x*b.w+a.y*b.z-a.z*b.y, a.w*b.y-a.x*b.z+a.y*b.w+a.z*b.x, a.w*b.z+a.x*b.y-a.y*b.x+a.z*b.w};}
AI Q cj(Q a){return (Q){a.w,-a.x,-a.y,-a.z};}
AI Q add(Q a,Q b){return (Q){a.w+b.w,a.x+b.x,a.y+b.y,a.z+b.z};}
AI Q sc(F s,Q a){return (Q){s*a.w,s*a.x,s*a.y,s*a.z};}
AI F dot(Q a,Q b){return a.w*b.w+a.x*b.x+a.y*b.y+a.z*b.z;}
AI F set(float v){return (F){0}+v;}
AI F sel(I m,F a,F b){return (F)((m&(I)a)|(~m&(I)b));}
AI F vsqrt(F a){return __builtin_elementwise_sqrt(a);}
static W S[4];
AI F U01(void){W r=S[0]+S[3],t=S[1]<<9;S[2]^=S[0];S[3]^=S[1];S[1]^=S[2];S[0]^=S[3];S[2]^=t;S[3]=(S[3]<<11)|(S[3]>>21);
  return (F)((r>>9)|0x3f800000u)-0.99999994f;}
AI F vlog(F x){I u=(I)x;I e=((u-0x3f3504f3)>>23);u=u-(e<<23);F m=(F)u-1.0f;F fe=__builtin_convertvector(e,F);F z=m*m;
  F p=7.0376836292E-2f*m-1.1514610310E-1f;p=p*m+1.1676998740E-1f;p=p*m-1.2420140846E-1f;p=p*m+1.4249322787E-1f;p=p*m-1.6668057665E-1f;p=p*m+2.0000714765E-1f;p=p*m-2.4999993993E-1f;p=p*m+3.3333331174E-1f;
  F y=m*z*p;y=y-2.12194440e-4f*fe-0.5f*z;return m+y+0.693359375f*fe;}
AI F sinhalf(F z){/* sin(pi z/2), |z|<=1 */F t=z*1.5707963267949f,s=t*t;F p=-2.3889859e-8f*s+2.7525562e-6f;p=p*s-1.9840874e-4f;p=p*s+8.3333310e-3f;p=p*s-1.6666667e-1f;return t+t*s*p;}
AI F coshalf(F z){F t=z*1.5707963267949f,s=t*t;F p=-2.605e-7f*s+2.47609e-5f;p=p*s-1.3888397e-3f;p=p*s+4.16666418e-2f;p=p*s-0.5f;return 1.0f+s*p;}
static int V,l[4],*f,*g;static Q*U;static float*sg;static float bb[2],cc[2];static int PL;
#define NO 16
#ifndef NOR
#define NOR 1 /* over-relaxation sweeps per cycle */
#endif
static const char*NAMES="wE wM w2E w2M rectS rectL rectM copS copL copM chairT chairX chairM perpT perpX perpM";
static double ACC=0,TRY=0;
/* the six half loops: w_j = <U,h_j>, h_{2k} forward, h_{2k+1} backward in the k-th direction n != m */
AI void half(int s,int m,Q*h){int k=0;const float*q=sg+24*s+6*m;int sm=f[4*s+m];for(int n=0;n<4;n++)if(n!=m){
  Q a=mm(mm(U[4*s+n],U[4*f[4*s+n]+m]),cj(U[4*sm+n]));int d=g[4*s+n];Q b=mm(mm(cj(U[4*d+n]),U[4*d+m]),U[4*g[4*sm+n]+n]);
  h[2*k]=sc(set(q[2*k]),a);h[2*k+1]=sc(set(q[2*k+1]),b);k++;}}
AI void sweep(const int hb,const int adj,const int raw,double acc[NO][LN]){F A[NO];for(int i=0;i<NO;i++)A[i]=set(0);F na=set(0);
  for(int s=0;s<V;s++){for(int m=0;m<4;m++){Q h[6],H[3];half(s,m,h);Q T={set(0),set(0),set(0),set(0)};
    for(int k=0;k<3;k++){H[k]=add(h[2*k],h[2*k+1]);T=add(T,sc(set(bb[!(m==0||k==0)]),H[k]));}
    F B2=dot(T,T)+1e-12f;F B=vsqrt(B2);F iB=1.0f/B;Q n=sc(iB,T);Q*u=U+4*s+m;Q old=*u,nu;
    if(hb){
      F a,b;/* E[w_i w_j | rest] = a (h_i.h_j) + b (n.h_i)(n.h_j) */ F r=set(0);
      if(!raw){F t=B/(B+4.0f),y=2.4f*t-1.0f,q=set(RC[RD]);for(int i=RD-1;i>=0;i--)q=q*y+RC[i];r=t*q;F x3=q/(B+4.0f);/* r/B */a=x3;b=1.0f-4.0f*x3;}
      F nh[6],cp[3];Q e=raw?old:n;for(int j=0;j<6;j++)nh[j]=dot(e,h[j]);if(raw){r=set(1);a=set(0);b=set(1);}
      F nH[3];for(int k=0;k<3;k++){nH[k]=nh[2*k]+nh[2*k+1];cp[k]=dot(h[2*k],h[2*k+1]);}
      F h01=dot(H[0],H[1]),h02=dot(H[0],H[2]),h12=dot(H[1],H[2]);
      F w2[3],pr[3];for(int k=0;k<3;k++){float z0=sg[24*s+6*m+2*k];w2[k]=a*(2.0f*z0*z0)+b*(nh[2*k]*nh[2*k]+nh[2*k+1]*nh[2*k+1]);pr[k]=a*cp[k]+b*nh[2*k]*nh[2*k+1];}
      F p01=a*h01+b*nH[0]*nH[1],p02=a*h02+b*nH[0]*nH[2],p12=a*h12+b*nH[1]*nH[2];
      if(m==0){A[0]+=r*(nH[0]+nH[1]+nH[2]);A[2]+=w2[0]+w2[1]+w2[2];A[4]+=cp[0]+cp[1]+cp[2];A[7]+=pr[0]+pr[1]+pr[2];A[10]+=h01+h02+h12;A[13]+=p01+p02+p12;}
      else{A[0]+=r*nH[0];A[1]+=r*(nH[1]+nH[2]);A[2]+=w2[0];A[3]+=w2[1]+w2[2];A[5]+=cp[0];A[6]+=cp[1]+cp[2];A[8]+=pr[0];A[9]+=pr[1]+pr[2];
        A[11]+=h01+h02;A[12]+=h12;A[14]+=p01+p02;A[15]+=p12;}
      F c2=0.5f-0.5f*sinhalf(2.0f*U01()-1.0f);/* cos^2 of a uniform angle */ F de=-(vlog(U01())+c2*vlog(U01()))*iB;F r4=U01();
      I ok=(r4*r4<=1.0f-0.5f*de)&(B>1e-4f);F a0=1.0f-de;F rr=1.0f-a0*a0;rr=vsqrt(sel(rr>0,rr,set(0)));
      F ct=2.0f*U01()-1.0f,st=vsqrt(1.0f-ct*ct)*rr,ph=2.0f*U01()-1.0f,sp=sinhalf(ph),cph=coshalf(ph);
      Q G={a0,st*(1.0f-2.0f*sp*sp),st*(2.0f*sp*cph),ct*rr};nu=mm(G,n);
      F nn=1.5f-0.5f*dot(nu,nu);nu=sc(nn,nu);
      na+=sel(ok,set(1),set(0));
      if(adj){F d=set(0);for(int j=0;j<6;j++){F x=dot(nu,h[j]),y=dot(old,h[j]);d+=cc[!(m==0||j<2)]*(x*x-y*y);}F lu=vlog(U01());ok=ok&(lu<=d);}
      u->w=sel(ok,nu.w,old.w);u->x=sel(ok,nu.x,old.x);u->y=sel(ok,nu.y,old.y);u->z=sel(ok,nu.z,old.z);
    }else{F t=2.0f*dot(old,n);nu=(Q){t*n.w-old.w,t*n.x-old.x,t*n.y-old.y,t*n.z-old.z};F nn=1.5f-0.5f*dot(nu,nu);nu=sc(nn,nu);
      if(adj){F d=set(0);for(int j=0;j<6;j++){F x=dot(nu,h[j]),y=dot(old,h[j]);d+=cc[!(m==0||j<2)]*(x*x-y*y);}I ok=vlog(U01())<=d;
        u->w=sel(ok,nu.w,old.w);u->x=sel(ok,nu.x,old.x);u->y=sel(ok,nu.y,old.y);u->z=sel(ok,nu.z,old.z);}
      else *u=nu;}}
   if(hb&&((s&15)==15||s==V-1)){for(int i=0;i<NO;i++){for(int j=0;j<LN;j++)acc[i][j]+=A[i][j];A[i]=set(0);}}}
  if(hb){for(int j=0;j<LN;j++)ACC+=na[j];TRY+=LN*4.*V;}}
static void hbR(double a[NO][LN]){sweep(1,0,0,a);} static void hbW(double a[NO][LN]){sweep(1,0,1,a);} static void hbA(double a[NO][LN]){sweep(1,1,1,a);}
static void orN(void){sweep(0,0,0,0);} static void orA(void){sweep(0,1,0,0);}
static double cpu(void){struct rusage u;getrusage(RUSAGE_SELF,&u);return u.ru_utime.tv_sec+1e-6*u.ru_utime.tv_usec+u.ru_stime.tv_sec+1e-6*u.ru_stime.tv_usec;}
/* all 16 sums over the box on one fixed field, plain values; for the covariances */
static void snap(double e[NO][LN]){for(int i=0;i<NO;i++)for(int j=0;j<LN;j++)e[i][j]=0;F A[NO];for(int i=0;i<NO;i++)A[i]=set(0);
  for(int s=0;s<V;s++){for(int m=0;m<4;m++){Q h[6];half(s,m,h);F w[6],W1[3],pr[3],w2[3],cp[3];Q H[3];Q old=U[4*s+m];
    for(int j=0;j<6;j++)w[j]=dot(old,h[j]);for(int k=0;k<3;k++){W1[k]=w[2*k]+w[2*k+1];w2[k]=w[2*k]*w[2*k]+w[2*k+1]*w[2*k+1];pr[k]=w[2*k]*w[2*k+1];cp[k]=dot(h[2*k],h[2*k+1]);H[k]=add(h[2*k],h[2*k+1]);}
    F h01=dot(H[0],H[1]),h02=dot(H[0],H[2]),h12=dot(H[1],H[2]),p01=W1[0]*W1[1],p02=W1[0]*W1[2],p12=W1[1]*W1[2];
    if(m==0){A[0]+=W1[0]+W1[1]+W1[2];A[2]+=w2[0]+w2[1]+w2[2];A[4]+=cp[0]+cp[1]+cp[2];A[7]+=pr[0]+pr[1]+pr[2];A[10]+=h01+h02+h12;A[13]+=p01+p02+p12;}
    else{A[0]+=W1[0];A[1]+=W1[1]+W1[2];A[2]+=w2[0];A[3]+=w2[1]+w2[2];A[5]+=cp[0];A[6]+=cp[1]+cp[2];A[8]+=pr[0];A[9]+=pr[1]+pr[2];A[11]+=h01+h02;A[12]+=h12;A[14]+=p01+p02;A[15]+=p12;}}
   if((s&15)==15||s==V-1)for(int i=0;i<NO;i++){for(int j=0;j<LN;j++)e[i][j]+=(i<4?0.25:1.0)*A[i][j];A[i]=set(0);}}}
static double now(void){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+1e-9*t.tv_nsec;}
int main(int c,char**v){if(c<16){fprintf(stderr,"args\n");return 1;}V=1;for(int d=0;d<4;d++){l[d]=atoi(v[1+d]);V*=l[d];}
  bb[0]=atof(v[5]);bb[1]=atof(v[6]);cc[0]=atof(v[7]);cc[1]=atof(v[8]);int tw=atoi(v[9]),raw=atoi(v[10]);PL=atoi(v[11]);double sec=atof(v[12]);int nb=atoi(v[13]);uint64_t sd=strtoull(v[14],0,10);int sn=atoi(v[15]);
  for(int i=0;i<4;i++)for(int j=0;j<LN;j++){uint64_t z=(sd*1000003ULL+(uint64_t)(i*LN+j)+1)*0x9E3779B97F4A7C15ULL;z=(z^(z>>30))*0xBF58476D1CE4E5B9ULL;z=(z^(z>>27))*0x94D049BB133111EBULL;S[i][j]=(uint32_t)((z^(z>>31))>>16);}
  for(int i=0;i<100;i++)U01();
  f=malloc(16*V);g=malloc(16*V);U=aligned_alloc(64,4*V*sizeof(Q));sg=malloc(24*V*sizeof(float));
  for(int s=0;s<V;s++){int r=s,st=1,x[4];for(int d=0;d<4;d++){x[d]=r%l[d];r/=l[d];f[4*s+d]=s+st*(((x[d]+1)%l[d])-x[d]);g[4*s+d]=s+st*(((x[d]+l[d]-1)%l[d])-x[d]);st*=l[d];}
    for(int m=0;m<4;m++){U[4*s+m]=(Q){set(1),set(0),set(0),set(0)};int k=0;for(int n=0;n<4;n++)if(n!=m){int lo=m<n?m:n,hi=m<n?n:m;for(int e=0;e<2;e++){float z=1;
      if(PL&&!(lo==0&&hi==1))z=0; if(lo==0&&((tw>>(hi-1))&1)){int a=x[m],b=x[n];if(e)b=(b+l[n]-1)%l[n];/* corner of the plaquette */if(a==l[m]-1&&b==l[n]-1)z=-z;}
      sg[24*s+6*m+2*k+e]=z;}k++;}}}
  int adj=(cc[0]!=0||cc[1]!=0);void(*H)(double[NO][LN])=adj?hbA:raw?hbW:hbR;void(*O)(void)=adj?orA:orN;
  static double a[NO][LN];double t0=now();int nt=0;while(nt<400||now()-t0<0.08*sec){H(a);for(int q=0;q<NOR;q++)O();nt++;}
  double c1=cpu(),t1=now(),tc=(t1-t0)/nt;long per=(long)(0.92*sec/nb/tc);if(per<4)per=4;ACC=TRY=0;
  printf("# %d %d %d %d bE %.5f bM %.5f cE %.5f cM %.5f twist %d raw %d planar %d seed %llu therm %d cycles/bin %ld us/cycle %.2f\n# %s\n",l[0],l[1],l[2],l[3],bb[0],bb[1],cc[0],cc[1],tw,raw,PL,(unsigned long long)sd,nt,per,1e6*tc,NAMES);
  static double e[NO][LN],M1[NO][LN],M2[NO*(NO+1)/2][LN],cen[NO];if(sn){int K=300;for(int k=0;k<K;k++){H(a);O();snap(e);for(int i=0;i<NO;i++)for(int j=0;j<LN;j++)cen[i]+=e[i][j]/K/LN;}
    printf("c ");for(int i=0;i<NO;i++)printf("%.9g ",cen[i]);printf("\n");double t2=now();for(int k=0;k<100;k++){H(a);O();snap(e);}tc=(now()-t2)/100*1.1;per=(long)(0.9*sec/nb/tc);if(per<4)per=4;t1=now();c1=cpu();}
  if(c>16)per=atol(v[16]);/* fixed length of a bin, only for the seed test */
  int done=0;for(int b=0;b<8*nb&&(b<8||now()-t0<sec);b++){/* bins of equal length until the time is used */for(int i=0;i<NO;i++)for(int j=0;j<LN;j++)a[i][j]=0;for(long k=0;k<per;k++){H(a);for(int q=0;q<NOR;q++)O();
      if(sn){snap(e);for(int i=0;i<NO;i++)for(int j=0;j<LN;j++){e[i][j]-=cen[i];M1[i][j]+=e[i][j];}int q=0;for(int i=0;i<NO;i++)for(int i2=i;i2<NO;i2++,q++)for(int j=0;j<LN;j++)M2[q][j]+=e[i][j]*e[i2][j];}}
    if(sn)for(int j=0;j<LN;j++){printf("v ");for(int i=0;i<NO;i++){printf("%.7g ",M1[i][j]/per);M1[i][j]=0;}for(int q=0;q<NO*(NO+1)/2;q++){printf("%.7g ",M2[q][j]/per);M2[q][j]=0;}printf("\n");}
    for(int j=0;j<LN;j++){for(int i=0;i<NO;i++)printf("%.9g ",a[i][j]/((double)per*V*(i<4?4:1)));printf("\n");}done++;}
  printf("# acc %.4f bins %d time %.1f cpu %.1f cpu-ns/link/copy/cycle %.2f\n",ACC/TRY,done,now()-t0,cpu(),(cpu()-c1)/done/per/(4.*V*LN)*1e9);return 0;}
