/* 4D SU(2) Wilson theory, weight exp(b sum_p tr U_p/2). dP/db = 96 T^4 [u(T x (2T)^3) - u((2T)^4)], u = mean of tr U_p/2.
   One heat-bath sweep (Kennedy-Pendleton for large staple, Creutz for small) and one over-relaxation sweep per measurement.
   Floating point, statistical errors from 50 bins, NOT a proof.   cc -O3 -o mc_step mc_step.c -lm
   mc_step s T b sec seed [factor]  : dP/db;  factor (default 1) multiplies b in the (2T)^4 box only (PLANTED error); factor 0 = PLANTED wrong update on T=1
   mc_step p L b sec seed           : plaquette on L^4 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
#include <time.h>
typedef struct{double w,x,y,z;} Q;
static uint64_t S0,S1;
static inline double R(void){uint64_t a=S0,b=S1;S0=b;a^=a<<23;S1=a^b^(a>>17)^(b>>26);return (((S1+b)>>11)+0.5)*0x1.0p-53;}
static inline Q mm(Q a,Q b){return (Q){a.w*b.w-a.x*b.x-a.y*b.y-a.z*b.z, a.w*b.x+a.x*b.w+a.y*b.z-a.z*b.y, a.w*b.y-a.x*b.z+a.y*b.w+a.z*b.x, a.w*b.z+a.x*b.y-a.y*b.x+a.z*b.w};}
static inline Q cj(Q a){return (Q){a.w,-a.x,-a.y,-a.z};}
typedef struct{int V,l[4];int *f,*g;Q *U;} Lat;
static Lat mk(int T,int L){Lat A;A.l[0]=T;A.l[1]=A.l[2]=A.l[3]=L;A.V=T*L*L*L;A.f=malloc(4*A.V*sizeof(int));A.g=malloc(4*A.V*sizeof(int));A.U=malloc(4*A.V*sizeof(Q));
  for(int s=0;s<A.V;s++){int r=s,st=1;for(int d=0;d<4;d++){int c=r%A.l[d];r/=A.l[d];A.f[4*s+d]=s+st*(((c+1)%A.l[d])-c);A.g[4*s+d]=s+st*(((c+A.l[d]-1)%A.l[d])-c);st*=A.l[d];A.U[4*s+d]=(Q){1,0,0,0};}}return A;}
static inline Q staple(Lat*A,int s,int d,int skip0){Q t={0,0,0,0};Q*U=A->U;int sd=A->f[4*s+d];
  for(int n=skip0;n<4;n++)if(n!=d){Q a=mm(mm(U[4*sd+n],cj(U[4*A->f[4*s+n]+d])),cj(U[4*s+n]));int m=A->g[4*s+n];
    Q b=mm(mm(cj(U[4*A->f[4*m+d]+n]),cj(U[4*m+d])),U[4*m+n]);t.w+=a.w+b.w;t.x+=a.x+b.x;t.y+=a.y+b.y;t.z+=a.z+b.z;}return t;}
/* On T=1 a spatial link enters its time plaquette twice, so the action is not linear in it. There the heat bath uses the
   spatial staples only and the time plaquette is put in by accept/reject; no over-relaxation of spatial links. */
static int NOFIX=0; /* 1 = PLANTED: ignore this and treat the double occurrence as linear */
static inline double tp(Lat*A,int s,int d,Q u){Q g=mm(mm(A->U[4*s],u),cj(mm(u,A->U[4*A->f[4*s+d]])));return g.w;}
static void hb(Lat*A,double b){for(int s=0;s<A->V;s++)for(int d=0;d<4;d++){int one=(A->l[0]==1&&d>0&&!NOFIX);Q old=A->U[4*s+d];Q t=staple(A,s,d,one);double k=sqrt(t.w*t.w+t.x*t.x+t.y*t.y+t.z*t.z);if(k<1e-14){k=1e-14;t.w=k;}double B=b*k,a;
  if(B>1.6){for(;;){double c=cos(2*M_PI*R());double e=-(log(R())*c*c+log(R()))/B;double r=R();a=1-e;if(r*r<=1-0.5*e&&a>=-1)break;}}
  else for(;;){a=2*R()-1;double r=R();if(r*r<(1-a*a)*exp(2*B*(a-1)))break;}
  double q=sqrt(fmax(0.,1-a*a)),c=2*R()-1,p=2*M_PI*R(),h=sqrt(1-c*c)*q;Q g={a,h*cos(p),h*sin(p),c*q};Q v={t.w/k,-t.x/k,-t.y/k,-t.z/k};Q nu=mm(g,v);if(one&&R()>=exp(b*(tp(A,s,d,nu)-tp(A,s,d,old))))continue;A->U[4*s+d]=nu;}}
static void ovr(Lat*A){for(int s=0;s<A->V;s++)for(int d=0;d<4;d++){if(A->l[0]==1&&d>0)continue;Q t=staple(A,s,d,0);double k2=t.w*t.w+t.x*t.x+t.y*t.y+t.z*t.z;if(k2<1e-20)continue;Q v=cj(t);Q r=mm(mm(v,cj(A->U[4*s+d])),v);r.w/=k2;r.x/=k2;r.y/=k2;r.z/=k2;
  double n=1/sqrt(r.w*r.w+r.x*r.x+r.y*r.y+r.z*r.z);r.w*=n;r.x*=n;r.y*=n;r.z*=n;A->U[4*s+d]=r;}}
static double pl(Lat*A){double t=0;Q*U=A->U;for(int s=0;s<A->V;s++)for(int m=0;m<4;m++)for(int n=m+1;n<4;n++){Q a=mm(U[4*s+m],U[4*A->f[4*s+m]+n]),b=mm(U[4*s+n],U[4*A->f[4*s+n]+m]);t+=a.w*b.w+a.x*b.x+a.y*b.y+a.z*b.z;}return t/(6.*A->V);}
#define NB 50
static void go(int T,int L,double b,double sec,double*m,double*e,long*cnt){Lat A=mk(T,L);clock_t c0=clock();for(int i=0;i<200;i++){hb(&A,b);ovr(&A);}
  double bs[NB]={0};long n[NB]={0};for(int k=0;k<NB;k++){double end=sec*(k+1)/NB;do{hb(&A,b);ovr(&A);bs[k]+=pl(&A);n[k]++;}while((double)(clock()-c0)/CLOCKS_PER_SEC<end);}
  double M=0,W=0,E=0;for(int k=0;k<NB;k++){M+=bs[k];W+=n[k];}M/=W;for(int k=0;k<NB;k++){double x=bs[k]/n[k]-M;E+=x*x;}*m=M;*e=sqrt(E/NB/(NB-1));*cnt=(long)W;free(A.f);free(A.g);free(A.U);}
int main(int c,char**v){int T=atoi(v[2]);double b=atof(v[3]),sec=atof(v[4]);S0=88172645463325252ULL^((uint64_t)atoi(v[5])*0x9E3779B97F4A7C15ULL);S1=0x2545F4914F6CDD1DULL+atoi(v[5]);for(int i=0;i<50;i++)R();
  double m1,e1,m2,e2;long n1,n2;
  if(v[1][0]=='p'){go(T,T,b,sec,&m1,&e1,&n1);printf("PLAQ L=%d b=%.4f u=%.7f err=%.7f n=%ld\n",T,b,m1,e1,n1);return 0;}
  double fac=c>6?atof(v[6]):1;if(fac==0){NOFIX=1;fac=1;}go(T,2*T,b,sec/2,&m1,&e1,&n1);go(2*T,2*T,b*fac,sec/2,&m2,&e2,&n2);double w=96.*T*T*T*T;
  printf("STEP T=%d b=%.4f u_box=%.7f(%.7f) u_cube=%.7f(%.7f) dPdb=%.4f err=%.4f n=%ld,%ld fac=%.3f\n",T,b,m1,e1,m2,e2,w*(m1-m2),w*hypot(e1,e2),n1,n2,fac);return 0;}
