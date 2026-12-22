/* 4D SU(2) Wilson, weight exp(b sum tr U_p/2), torus n^4: G_n(b) = b E[S], S = sum_p (1 - tr U_p/2). Heat bath (Kennedy-Pendleton).
   Floating point, statistical errors, not a proof. cc -O3 -march=native -o $BIN/wk wk.c -lm ; wk n b sweeps seed [planted] */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
typedef struct{double a,b,c,d;} Q;
static uint64_t s[4]; static inline uint64_t rl(uint64_t x,int k){return (x<<k)|(x>>(64-k));}
static inline double U(void){uint64_t r=rl(s[1]*5,7)*9,t=s[1]<<17;s[2]^=s[0];s[3]^=s[1];s[1]^=s[2];s[0]^=s[3];s[2]^=t;s[3]=rl(s[3],45);return ((r>>11)+0.5)*0x1.0p-53;}
static inline Q mul(Q x,Q y){Q z={x.a*y.a-x.b*y.b-x.c*y.c-x.d*y.d,x.a*y.b+x.b*y.a+x.c*y.d-x.d*y.c,x.a*y.c-x.b*y.d+x.c*y.a+x.d*y.b,x.a*y.d+x.b*y.c-x.c*y.b+x.d*y.a};return z;}
static inline Q dg(Q x){Q z={x.a,-x.b,-x.c,-x.d};return z;}
int main(int ac,char**v){int n=atoi(v[1]);double b=atof(v[2]);long N=atol(v[3]);s[0]=atol(v[4]);s[1]=987654321;s[2]=5555;s[3]=424242;for(int i=0;i<200;i++)U();
 int pl=ac>5;int V=n*n*n*n;int*up=malloc(16*V),*dn=malloc(16*V);Q*u=malloc(4*V*sizeof(Q));
 for(int x=0;x<V;x++){int y=x,st=1;for(int i=0;i<4;i++){int c=y%n;y/=n;up[4*x+i]=x+((c+1)%n-c)*st;dn[4*x+i]=x+((c+n-1)%n-c)*st;st*=n;double t=U();Q o={cos(3*t),0,0,sin(3*t)};u[4*x+i]=o;}}
 long th=N/20+500;double bm[40]={0};long m=N/40;
 for(long it=-th;it<40*m;it++){
  for(int x=0;x<V;x++)for(int mu=0;mu<4;mu++){Q S={0,0,0,0};int xm=up[4*x+mu];
   for(int k=0;k<4;k++)if(k!=mu){int xn=up[4*x+k],y=dn[4*x+k];Q t=mul(mul(u[4*xm+k],dg(u[4*xn+mu])),dg(u[4*x+k]));
    Q w=mul(mul(dg(u[4*up[4*y+mu]+k]),dg(u[4*y+mu])),u[4*y+k]);S.a+=t.a+w.a;S.b+=t.b+w.b;S.c+=t.c+w.c;S.d+=t.d+w.d;}
   double k=sqrt(S.a*S.a+S.b*S.b+S.c*S.c+S.d*S.d),B=b*k,a0;
   for(;;){double c=cos(2*M_PI*U());double dl=-(log(U())+c*c*log(U()))/B;double r=U();if(pl||r*r<=1-0.5*dl){a0=1-dl;if(a0>-1)break;}}
   double r=sqrt(fmax(0,1-a0*a0)),c=2*U()-1,f=2*M_PI*U(),q=sqrt(1-c*c);Q g={a0,r*q*cos(f),r*q*sin(f),r*c};Q z={S.a/k,-S.b/k,-S.c/k,-S.d/k};u[4*x+mu]=mul(g,z);
  }
  if(it<0)continue;double t=0;for(int x=0;x<V;x++)for(int i=0;i<4;i++)for(int k=i+1;k<4;k++){Q p=mul(mul(u[4*x+i],u[4*up[4*x+i]+k]),mul(dg(u[4*up[4*x+k]+i]),dg(u[4*x+k])));t+=1-p.a;}
  bm[it/m]+=b*t/m;}
 double M=0,E=0;for(int i=0;i<40;i++)M+=bm[i]/40;for(int i=0;i<40;i++)E+=(bm[i]-M)*(bm[i]-M);
 printf("n=%d b=%g G=%.5f err=%.5f  G-(9V-3)/2=%.5f sweeps=%ld%s\n",n,b,M,sqrt(E/40/39),M-(9*V-3)/2.,N,pl?" PLANTED":"");return 0;}
