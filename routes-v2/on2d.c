/* 2D O(N) model, weight exp(b sum_<xy> s_x.s_y), N = 1..4, n x n against 2n x 2n torus.  Multi-cluster update (reflection).
   Prints dD/db = 4 <S>_n - <S>_2n = 8 n^2 [u(n)-u(2n)], S = sum over bonds.  Evidence only.  cc -O3 -o on2d on2d.c -lm ; on2d N n b sec seed */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
#include <time.h>
static uint64_t S0,S1; static inline double R(void){uint64_t a=S0,b=S1;S0=b;a^=a<<23;S1=a^b^(a>>17)^(b>>26);return (((S1+b)>>11)+0.5)*0x1.0p-53;}
static double gs(void){return sqrt(-2*log(R()))*cos(2*M_PI*R());}
static int N; static int fnd(int*p,int i){while(p[i]!=i){p[i]=p[p[i]];i=p[i];}return i;}
#define NB 40
static void go(int L,double b,double sec,double*m,double*e,long*cnt){int V=L*L;double*s=malloc(8L*N*V),*q=malloc(8L*V);int*p=malloc(4L*V);signed char*f=malloc(V);
  for(int i=0;i<V;i++)for(int a=0;a<N;a++)s[N*i+a]=(a==0);double bs[NB]={0};long n[NB]={0};clock_t c0=clock();
  for(int k=-1;k<NB;k++){double end=sec*(k+2)/(NB+1);long it=0;do{double r[4],z=0;for(int a=0;a<N;a++){r[a]=gs();z+=r[a]*r[a];}z=1/sqrt(z);for(int a=0;a<N;a++)r[a]*=z;
    for(int i=0;i<V;i++){double t=0;for(int a=0;a<N;a++)t+=r[a]*s[N*i+a];q[i]=t;p[i]=i;f[i]=-1;}
    for(int y=0;y<L;y++)for(int x=0;x<L;x++){int i=y*L+x,j[2]={y*L+(x+1)%L,((y+1)%L)*L+x};for(int d=0;d<2;d++){double w=q[i]*q[j[d]];if(w>0&&R()>exp(-2*b*w)){int A=fnd(p,i),B=fnd(p,j[d]);if(A!=B){if(A<B)p[B]=A;else p[A]=B;}}}}
    for(int i=0;i<V;i++){int A=fnd(p,i);if(f[A]<0)f[A]=R()<0.5;if(f[A])for(int a=0;a<N;a++)s[N*i+a]-=2*q[i]*r[a];}
    if(k<0){if(it%50==0)for(int i=0;i<V;i++){double t=0;for(int a=0;a<N;a++)t+=s[N*i+a]*s[N*i+a];t=1/sqrt(t);for(int a=0;a<N;a++)s[N*i+a]*=t;}}
    else{double t=0;for(int y=0;y<L;y++)for(int x=0;x<L;x++){double*u=s+N*(y*L+x),*v=s+N*(y*L+(x+1)%L),*w=s+N*(((y+1)%L)*L+x);for(int a=0;a<N;a++)t+=u[a]*(v[a]+w[a]);}bs[k]+=t;n[k]++;}
    it++;}while((double)(clock()-c0)/CLOCKS_PER_SEC<end);}
  double M=0,W=0,E=0;for(int k=0;k<NB;k++){M+=bs[k];W+=n[k];}M/=W;for(int k=0;k<NB;k++){double x=bs[k]/n[k]-M;E+=x*x;}*m=M;*e=sqrt(E/NB/(NB-1));*cnt=(long)W;free(s);free(q);free(p);free(f);}
int main(int c,char**v){N=atoi(v[1]);int n=atoi(v[2]);double b=atof(v[3]),sec=atof(v[4]);S0=88172645463325252ULL^((uint64_t)atoi(v[5])*0x9E3779B97F4A7C15ULL);S1=0x2545F4914F6CDD1DULL+atoi(v[5]);for(int i=0;i<50;i++)R();
  double m1,e1,m2,e2;long n1,n2;go(n,b,sec*0.4,&m1,&e1,&n1);go(2*n,b,sec*0.6,&m2,&e2,&n2);double D=4*m1-m2,E=hypot(4*e1,e2);
  printf("O(%d) n=%d b=%.3f u=%.6f dD/db=%.4f err=%.4f ratio=%.1f sweeps=%ld,%ld\n",N,n,b,m1/(2.*n*n),D,E,D/E,n1,n2);return 0;}
