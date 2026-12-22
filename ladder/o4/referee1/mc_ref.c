/* Referee check of the level W in O4.md, 4.2: written from scratch. O(4) spins on T (time) x 2T, weight exp(b sum s.s').
   Swendsen-Wang update along a random axis r; bond activity decided first, clusters by breadth-first search with a
   seam parity on every site; W = Prob(some cluster closes an odd loop in time) = 1 - Z_r/Z.
   usage: mc_ref T b sweeps seed ; build: cc -O3 mc_ref.c -lm (binary not kept) */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
static uint64_t x;static inline uint64_t R(void){x+=0x9e3779b97f4a7c15ULL;uint64_t z=x;z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL;z=(z^(z>>27))*0x94d049bb133111ebULL;return z^(z>>31);}
static inline double U(void){return (R()>>11)*0x1p-53;}
int main(int c,char**v){int T=atoi(v[1]),X=2*T,V=T*X;double b=atof(v[2]);long n=atol(v[3]);x=0xabcdef12345ULL*(uint64_t)atol(v[4])+V;
 double (*s)[4]=malloc(32*V),*p=malloc(8*V);char*bt=malloc(V),*bx=malloc(V),*par=malloc(V);int*st=malloc(4*V),*lab=malloc(4*V);
 for(int i=0;i<V;i++){s[i][0]=1;s[i][1]=s[i][2]=s[i][3]=0;}
 long th=n/10;double B[40]={0};long m[40]={0};
 for(long k=-th;k<n;k++){double r[4],q=0;do{q=0;for(int j=0;j<4;j++){r[j]=2*U()-1;q+=r[j]*r[j];}}while(q>1||q<1e-6);q=1/sqrt(q);
  for(int i=0;i<V;i++){double a=0,nn=0;for(int j=0;j<4;j++){a+=s[i][j]*r[j];nn+=s[i][j]*s[i][j];}if(!(k&127)){nn=1/sqrt(nn);for(int j=0;j<4;j++)s[i][j]*=nn;a*=nn;}p[i]=a*q;lab[i]=-1;}
  for(int t=0;t<T;t++)for(int y=0;y<X;y++){int i=t*X+y;double e=2*b*p[i]*p[t*X+(y+1)%X];bx[i]=e>0&&U()<-expm1(-e);e=2*b*p[i]*p[((t+1)%T)*X+y];bt[i]=e>0&&U()<-expm1(-e);}
  int odd=0;for(int o=0;o<V;o++)if(lab[o]<0){int fl=R()>>63,h=0,e=0;st[e++]=o;lab[o]=fl;par[o]=0;
   while(h<e){int i=st[h++],t=i/X,y=i%X;int nb[4]={t*X+(y+1)%X,t*X+(y+X-1)%X,((t+1)%T)*X+y,((t+T-1)%T)*X+y};int ac[4]={bx[i],bx[nb[1]],bt[i],bt[nb[3]]},sm[4]={0,0,t==T-1,t==0};
    for(int d=0;d<4;d++)if(ac[d]){int j=nb[d];if(lab[j]<0){lab[j]=fl;par[j]=par[i]^sm[d];st[e++]=j;}else if(par[j]!=(par[i]^sm[d]))odd=1;}
    if(fl){double a=2*p[i]*q;for(int d=0;d<4;d++)s[i][d]-=a*r[d];}}}
  if(k>=0){int g=k*40/n;B[g]+=odd;m[g]++;}}
 double M=0,E=0;for(int g=0;g<40;g++){B[g]/=m[g];M+=B[g]/40;}for(int g=0;g<40;g++)E+=(B[g]-M)*(B[g]-M);
 printf("T=%d b=%.4f sweeps=%ld seed=%s W=%.5f err=%.5f\n",T,b,n,v[4],M,sqrt(E/40/39));return 0;}
