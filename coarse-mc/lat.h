// SU(2) Wilson theory on time x space^ds, weight exp(b sum tr U_p/2), kept as slices U[s][v][i] and time-link layers G[l][v].
// 2L slices. Layer l joins slice l (bottom) to slice l+1. The two "cut" layers L-1 and 2L-1 have two targets:
//   layer L-1 : slice L with weight 1-lam, slice 0 with weight lam;  layer 2L-1: slice 0 with 1-lam, slice L with lam.
// lam=0: torus of time side 2L, weight integrates to Z(2L).  lam=1: two tori of time side L, Z(L)^2.
// So d/dlam log Z(lam) = b < S' - S > and P = 2 log Z(L) - log Z(2L) = int_0^1 b < S' - S >_lam dlam.  EVIDENCE only.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
typedef struct{double a,x,y,z;} Q;
static uint64_t s_[4];
static inline uint64_t rl(uint64_t x,int k){return (x<<k)|(x>>(64-k));}
static inline double U01(void){uint64_t r=rl(s_[1]*5,7)*9,t=s_[1]<<17;s_[2]^=s_[0];s_[3]^=s_[1];s_[1]^=s_[2];s_[0]^=s_[3];s_[2]^=t;s_[3]=rl(s_[3],45);return ((r>>11)+0.5)/9007199254740992.0;}
static void seed(uint64_t x){for(int i=0;i<4;i++){x+=0x9E3779B97F4A7C15ULL;uint64_t z=x;z=(z^(z>>30))*0xBF58476D1CE4E5B9ULL;z=(z^(z>>27))*0x94D049BB133111EBULL;s_[i]=z^(z>>31);}}
static double gauss(void){return sqrt(-2*log(U01()))*cos(2*M_PI*U01());}
static inline Q mul(Q p,Q q){Q r={p.a*q.a-p.x*q.x-p.y*q.y-p.z*q.z,p.a*q.x+p.x*q.a+p.y*q.z-p.z*q.y,p.a*q.y+p.y*q.a+p.z*q.x-p.x*q.z,p.a*q.z+p.z*q.a+p.x*q.y-p.y*q.x};return r;}
static inline Q dg(Q p){Q r={p.a,-p.x,-p.y,-p.z};return r;}
static inline void add(Q*S,Q A,double w){S->a+=w*A.a;S->x+=w*A.x;S->y+=w*A.y;S->z+=w*A.z;}
static inline double n2(Q p){return p.a*p.a+p.x*p.x+p.y*p.y+p.z*p.z;}
static inline Q nrm(Q u){double k=1/sqrt(n2(u));Q r={u.a*k,u.x*k,u.y*k,u.z*k};return r;}
static int ds,n,L,V,NS,up[512][3],dn[512][3];static double b,lam;static Q *U,*G;static double ws[512][3],wt[512][3];static double tw[3]={1,1,1}; // tw[i]: weight of the time plaquettes (t,i) at v_i=0 in layers 0 and L (twist.c)
#define UU(s,v,i) U[((s)*V+(v))*ds+(i)]
#define GG(l,v) G[(l)*V+(v)]
static inline int orn(int i,int j){return i+j-1;} // orientation of the plane (i,j)
static void geom(void){V=1;for(int i=0;i<ds;i++)V*=n;NS=2*L;int p[3]={1,n,n*n};for(int v=0;v<V;v++)for(int i=0;i<ds;i++){int x=(v/p[i])%n;up[v][i]=v+((x+1)%n-x)*p[i];dn[v][i]=v+((x+n-1)%n-x)*p[i];}
 for(int v=0;v<V;v++)for(int i=0;i<3;i++)ws[v][i]=wt[v][i]=1;U=malloc(sizeof(Q)*NS*V*ds);G=malloc(sizeof(Q)*NS*V);Q o={1,0,0,0};for(int i=0;i<NS*V*ds;i++)U[i]=o;for(int i=0;i<NS*V;i++)G[i]=o;}
static inline int tg(int l,int k,double*w){ // k-th target of layer l
 if(l!=L-1&&l!=NS-1){*w=1;return k?-1:l+1;} int st=(l==L-1)?L:0,sw=(l==L-1)?0:L; if(k==0){*w=1-lam;return st;} *w=lam;return sw;}
static inline double twf(int l,int v,int i){static const int d1=1;if(l!=0&&l!=L)return 1;int d=i==0?d1:(i==1?n:n*n);return (v/d)%n==0?tw[i]:1;}
static Q stU(int s,int v,int i){Q S={0,0,0,0};int vi=up[v][i];
 for(int j=0;j<ds;j++)if(j!=i){int vj=up[v][j],m=dn[v][j],mi=up[m][i],o=orn(i,j);
  if(ws[v][o])add(&S,mul(UU(s,vi,j),mul(dg(UU(s,vj,i)),dg(UU(s,v,j)))),ws[v][o]);
  if(ws[m][o])add(&S,mul(dg(UU(s,mi,j)),mul(dg(UU(s,m,i)),UU(s,m,j))),ws[m][o]);}
 double q=wt[v][i];if(q==0)return S;
 for(int k=0;k<2;k++){double w;int t=tg(s,k,&w);if(t>=0&&w>0)add(&S,mul(GG(s,vi),mul(dg(UU(t,v,i)),dg(GG(s,v)))),w*q*twf(s,v,i));} // s is the bottom slice
 for(int l=0;l<NS;l++){if(!(l+1==s||l==L-1||l==NS-1))continue;for(int k=0;k<2;k++){double w;int t=tg(l,k,&w);if(t==s&&w>0)add(&S,mul(dg(GG(l,vi)),mul(dg(UU(l,v,i)),GG(l,v))),w*q*twf(l,v,i));}}
 return S;}
static Q stG(int l,int v){Q S={0,0,0,0};for(int k=0;k<2;k++){double w;int t=tg(l,k,&w);if(t<0||w==0)continue;for(int i=0;i<ds;i++){int m=dn[v][i];
  if(wt[v][i])add(&S,mul(UU(t,v,i),mul(dg(GG(l,up[v][i])),dg(UU(l,v,i)))),w*wt[v][i]*twf(l,v,i));
  if(wt[m][i])add(&S,mul(dg(UU(t,m,i)),mul(dg(GG(l,m)),UU(l,m,i))),w*wt[m][i]*twf(l,m,i));}}return S;}
static Q haar(void){Q g={gauss(),gauss(),gauss(),gauss()};return nrm(g);}
static Q prop(Q S,int or,Q old){double k=sqrt(n2(S));if(k<1e-12)return or?old:haar();Q Wd={S.a/k,-S.x/k,-S.y/k,-S.z/k};
 if(or)return nrm(mul(Wd,mul(dg(old),Wd)));
 double al=b*k,a0;if(al<1.7){double e=exp(-2*al);do a0=1+log(e+U01()*(1-e))/al;while(U01()>sqrt(fmax(0,1-a0*a0)));}
 else{double d;do{double c=cos(2*M_PI*U01());d=-(log(U01())+log(U01())*c*c)/al;double r=U01();if(r*r<=1-0.5*d)break;}while(1);a0=1-d;}
 double rr=sqrt(fmax(0,1-a0*a0)),ct=2*U01()-1,ph=2*M_PI*U01(),st=sqrt(1-ct*ct);Q g={a0,rr*st*cos(ph),rr*st*sin(ph),rr*ct};return nrm(mul(g,Wd));}
// b*(S'-S): the integrand
static double integrand(void){double t=0;for(int c=0;c<2;c++){int l=c?NS-1:L-1,st=c?0:L,sw=c?L:0;for(int v=0;v<V;v++)for(int i=0;i<ds;i++)if(wt[v][i]){
  Q B=mul(mul(dg(GG(l,v)),UU(l,v,i)),GG(l,up[v][i]));Q A=UU(sw,v,i),C=UU(st,v,i);
  t+=wt[v][i]*(B.a*(A.a-C.a)+B.x*(A.x-C.x)+B.y*(A.y-C.y)+B.z*(A.z-C.z));}}return b*t;}
