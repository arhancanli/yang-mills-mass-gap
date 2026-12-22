/* Referee program 1 (from scratch): SU(2) heat bath on a periodic box, any sides (sides of length 2 have double links and
   both plaquettes), one coupling per plaquette class. Mean of chi_1/2 over a class by the exact average over each link.
   usage: lat MODE D L0..L(D-1) b s sweeps seed
   MODE all : every plaquette at b, mean over all          (log Z by integration in b)
   MODE slab: plaquettes in direction 0: slab 0 at s, slab 1 at 0, the others at b; mean over slab 0    (<W,K_s W>)
   MODE tw K: plaquettes (0,k) with x_0 = 0, x_k = 0 at s (k in the bit mask K), the others at b; mean over these (flux sectors) */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
typedef struct {double a,b,c,d;} Q;
static inline Q mul(Q p,Q q){Q r={p.a*q.a-p.b*q.b-p.c*q.c-p.d*q.d,p.a*q.b+p.b*q.a+p.c*q.d-p.d*q.c,p.a*q.c-p.b*q.d+p.c*q.a+p.d*q.b,p.a*q.d+p.b*q.c-p.c*q.b+p.d*q.a};return r;}
static inline Q inv(Q p){Q r={p.a,-p.b,-p.c,-p.d};return r;}
static uint64_t S[4]; static inline uint64_t rl(uint64_t x,int k){return x<<k|x>>(64-k);}
static inline double rnd(void){uint64_t r=S[0]+S[3],t=S[1]<<17;S[2]^=S[0];S[3]^=S[1];S[1]^=S[2];S[0]^=S[3];S[2]^=t;S[3]=rl(S[3],45);return ((r>>11)+0.5)*0x1p-53;}
static double RT[20001]; /* I_2(k)/I_1(k), k = i/1000 */
static double ratio(double k){double i1=0,i2=0,t=k/2;for(int j=0;j<80;j++){i1+=t;i2+=t*k/2/(j+2);t*=k*k/4/((j+1.)*(j+2));}return i1>0?i2/i1:0;}
static inline double R(double k){double x=k*1000;int i=(int)x;if(i>=20000)return ratio(k);x-=i;return RT[i]*(1-x)+RT[i+1]*x;}
#define MS 256
int D,L[4],V,nb[MS][4],pv[MS][4]; Q U[MS][4]; double B[MS*6]; char M[MS*6];
static int pr(int m,int n){if(m>n){int t=m;m=n;n=t;}return n*(n-1)/2+m;}
int main(int c,char**w){
  int a=1;const char*mode=w[a++];int mask=0;if(!strcmp(mode,"tw"))mask=atoi(w[a++]);D=atoi(w[a++]);V=1;for(int i=0;i<D;i++){L[i]=atoi(w[a++]);V*=L[i];}
  double b=atof(w[a++]),s=atof(w[a++]);long N=atol(w[a++]);uint64_t z=atol(w[a++])*0x9E3779B97F4A7C15ULL+77;
  for(int i=0;i<4;i++){z+=0x9E3779B97F4A7C15ULL;uint64_t y=z;y=(y^y>>30)*0xBF58476D1CE4E5B9ULL;y=(y^y>>27)*0x94D049BB133111EBULL;S[i]=y^y>>31;}
  for(int i=0;i<=20000;i++)RT[i]=ratio(i/1000.);
  int X[MS][4];for(int v=0;v<V;v++){int t=v;for(int i=0;i<D;i++){X[v][i]=t%L[i];t/=L[i];}}
  for(int v=0;v<V;v++){int st=1;for(int i=0;i<D;i++){nb[v][i]=X[v][i]==L[i]-1?v-st*(L[i]-1):v+st;st*=L[i];}}
  for(int v=0;v<V;v++)for(int i=0;i<D;i++)pv[nb[v][i]][i]=v;
  int np=D*(D-1)/2,nm=0;
  for(int v=0;v<V;v++)for(int n=1;n<D;n++)for(int m=0;m<n;m++){int p=v*np+pr(m,n);B[p]=b;M[p]=0;
    if(!strcmp(mode,"all"))M[p]=1;
    if(!strcmp(mode,"slab")&&m==0){B[p]=X[v][0]==0?s:0;M[p]=X[v][0]==0;}
    if(mask&&m==0&&(mask>>n&1)&&X[v][0]==0&&X[v][n]==0){B[p]=s;M[p]=1;}
    nm+=M[p];}
  for(int v=0;v<V;v++)for(int m=0;m<D;m++){Q o={1,0,0,0};U[v][m]=o;}
  double bin=0,s1=0,s2=0;int nbn=0;long th=N/20+50,BL=N/50;
  for(long it=-th;it<N;it++){double e=0;
    for(int v=0;v<V;v++)for(int m=0;m<D;m++){Q A={0,0,0,0},Am={0,0,0,0};
      for(int n=0;n<D;n++)if(n!=m){int q=pr(m,n),p=v*np+q,x=nb[v][m],y=nb[v][n];
        Q t=mul(mul(U[x][n],inv(U[y][m])),inv(U[v][n]));A.a+=B[p]*t.a;A.b+=B[p]*t.b;A.c+=B[p]*t.c;A.d+=B[p]*t.d;if(M[p]){Am.a+=t.a;Am.b+=t.b;Am.c+=t.c;Am.d+=t.d;}
        int d=pv[v][n],g=nb[d][m];p=d*np+q;t=mul(mul(inv(U[g][n]),inv(U[d][m])),U[d][n]);A.a+=B[p]*t.a;A.b+=B[p]*t.b;A.c+=B[p]*t.c;A.d+=B[p]*t.d;if(M[p]){Am.a+=t.a;Am.b+=t.b;Am.c+=t.c;Am.d+=t.d;}}
      double k=sqrt(A.a*A.a+A.b*A.b+A.c*A.c+A.d*A.d),x0;Q W={1,0,0,0};if(k>1e-14){W.a=A.a/k;W.b=A.b/k;W.c=A.c/k;W.d=A.d/k;}
      e+=R(k)*(W.a*Am.a+W.b*Am.b+W.c*Am.c+W.d*Am.d);
      if(k<1e-3){do x0=2*rnd()-1;while(rnd()>sqrt(1-x0*x0)*(1+k*x0)/(1+k));}
      else{double lo=exp(-2*k);do{x0=1+log(lo+(1-lo)*rnd())/k;}while(rnd()>sqrt(fmax(0,1-x0*x0)));}
      double r=sqrt(fmax(0,1-x0*x0)),ct=2*rnd()-1,st=sqrt(1-ct*ct),f=6.283185307179586*rnd();Q g={x0,r*st*cos(f),r*st*sin(f),r*ct};U[v][m]=mul(g,inv(W));
      if((it&1023)==0){Q*u=&U[v][m];double nn=1/sqrt(u->a*u->a+u->b*u->b+u->c*u->c+u->d*u->d);u->a*=nn;u->b*=nn;u->c*=nn;u->d*=nn;}}
    if(it>=0){bin+=e/(4*nm);if((it+1)%BL==0){bin/=BL;s1+=bin;s2+=bin*bin;nbn++;bin=0;}}}
  s1/=nbn;s2/=nbn;printf("%.10f %.3e %d\n",s1,sqrt((s2-s1*s1)/(nbn-1)),nm);return 0;}
