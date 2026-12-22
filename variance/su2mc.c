// SU(2) lattice gauge theory, weight exp(b sum_p s_p), s_p=(1/2)tr U_p, torus L^4. 1 heat bath (Kennedy-Pendleton) + 2 overrelaxation. EVIDENCE only.
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
typedef struct{double a,x,y,z;} Q;
static uint64_t s[4];
static inline uint64_t rl(uint64_t x,int k){return (x<<k)|(x>>(64-k));}
static inline double U01(void){uint64_t r=rl(s[1]*5,7)*9,t=s[1]<<17;s[2]^=s[0];s[3]^=s[1];s[1]^=s[2];s[0]^=s[3];s[2]^=t;s[3]=rl(s[3],45);return ((r>>11)+0.5)/9007199254740992.0;}
static inline Q mul(Q p,Q q){Q r={p.a*q.a-p.x*q.x-p.y*q.y-p.z*q.z,p.a*q.x+p.x*q.a+p.y*q.z-p.z*q.y,p.a*q.y+p.y*q.a+p.z*q.x-p.x*q.z,p.a*q.z+p.z*q.a+p.x*q.y-p.y*q.x};return r;}
static inline Q dg(Q p){Q r={p.a,-p.x,-p.y,-p.z};return r;}
static int L,V,*up,*dn;static Q*U;
static Q staple(int v,int m){Q S={0,0,0,0};for(int n=0;n<4;n++)if(n!=m){int vm=up[4*v+m],vn=up[4*v+n],w=dn[4*v+n],wm=up[4*w+m];
 Q A=mul(U[4*v+n],mul(U[4*vn+m],dg(U[4*vm+n])));Q B=mul(dg(U[4*w+n]),mul(U[4*w+m],U[4*wm+n]));
 S.a+=A.a+B.a;S.x+=A.x+B.x;S.y+=A.y+B.y;S.z+=A.z+B.z;}return S;}
static double act(void){double t=0;for(int v=0;v<V;v++)for(int m=0;m<4;m++)for(int n=m+1;n<4;n++){Q p=mul(mul(U[4*v+m],U[4*up[4*v+m]+n]),dg(mul(U[4*v+n],U[4*up[4*v+n]+m])));t+=p.a;}return t;}
static void sweep(double b,int or){for(int i=0;i<4*V;i++){int v=i/4,m=i%4;Q S=staple(v,m);double k=sqrt(S.a*S.a+S.x*S.x+S.y*S.y+S.z*S.z);Q W={S.a/k,S.x/k,S.y/k,S.z/k};
 if(or){U[i]=mul(W,mul(dg(U[i]),W));continue;}
 double al=b*k,a0,d;do{double c=cos(2*M_PI*U01());d=-(log(U01())+log(U01())*c*c)/al;double r=U01();if(r*r<=1-0.5*d)break;}while(1);
 a0=1-d;double rr=sqrt(fmax(0,1-a0*a0)),ct=2*U01()-1,ph=2*M_PI*U01(),st=sqrt(1-ct*ct);Q g={a0,rr*st*cos(ph),rr*st*sin(ph),rr*ct};
 Q u=mul(g,W);double nn=1/sqrt(u.a*u.a+u.x*u.x+u.y*u.y+u.z*u.z);u.a*=nn;u.x*=nn;u.y*=nn;u.z*=nn;U[i]=u;}}
int main(int c,char**a){double b=atof(a[1]);L=atoi(a[2]);int N=atoi(a[3]);s[0]=atoi(a[4])*7919+L;s[1]=(uint64_t)(b*1e6)+17;s[2]=0x9E3779B97F4A7C15ULL;s[3]=12345;for(int i=0;i<50;i++)U01();
 V=L*L*L*L;up=malloc(16*V);dn=malloc(16*V);U=malloc(4*V*sizeof(Q));int p[4]={1,L,L*L,L*L*L};
 for(int v=0;v<V;v++)for(int m=0;m<4;m++){int x=(v/p[m])%L;up[4*v+m]=v+(((x+1)%L)-x)*p[m];dn[4*v+m]=v+(((x+L-1)%L)-x)*p[m];Q o={1,0,0,0};U[4*v+m]=o;}
 for(int t=0;t<300+N/20;t++){sweep(b,0);sweep(b,1);sweep(b,1);}
 double*e=malloc(8*N),m=0;for(int t=0;t<N;t++){sweep(b,0);sweep(b,1);sweep(b,1);e[t]=act();m+=e[t];}m/=N;
 int B=50,k=N/B;double vv=0,em=0,ev=0;double*bm=calloc(B,8),*bv=calloc(B,8);for(int t=0;t<k*B;t++){double d=e[t]-m;vv+=d*d;bm[t/k]+=d/k;bv[t/k]+=d*d/k;}vv/=k*B;
 for(int j=0;j<B;j++){em+=bm[j]*bm[j];ev+=(bv[j]-vv)*(bv[j]-vv);}
 printf("%.3f %d %d %.6f %.6f %.5f %.5f\n",b,L,N,m,sqrt(em/(B*(B-1.))),vv,sqrt(ev/(B*(B-1.))));return 0;}
