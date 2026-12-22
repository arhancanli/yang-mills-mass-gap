/* Program A. Upper bound for the free energy of 4D Z2 gauge theory on the helical torus: sites Z_N, links (n,i): n -> n+g[i], g[3] the largest.
   One-site transfer matrix on the mod-2 cycles of the link window (H-representation, all numbers >= 0).
   Collatz-Wielandt over G steps: log(spectral radius) <= (1/G) log max (M^G v)/v. usage: helical_a g1 g2 g3 g4 steps plant t...  (plant=1: one plaquette factor uses 2t) */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
typedef uint64_t u64; typedef __uint128_t U;
int g[4],G,G2,E=0,id[64][4],Lm[128],Li[128];
static int popc(U x){return __builtin_popcountll((u64)x)+__builtin_popcountll((u64)(x>>64));}
int main(int ac,char**av){for(int i=0;i<4;i++)g[i]=atoi(av[1+i]);G=g[3];G2=0;for(int i=0;i<3;i++)if(g[i]>G2)G2=g[i];if(G2>=G)return 1;
 int steps=atoi(av[5]),plant=atoi(av[6]);
 /* extended window: links m in [0,G+1) for i<3 , [0,G2+1) for i=3 ; window n uses m in [0,G),[0,G2); window n+1 uses m in[1,G+1),[1,G2+1) */
 memset(id,-1,sizeof id);
 for(int m=0;m<=G;m++)for(int i=0;i<4;i++)if(m<(i<3?G+1:G2+1)){id[m][i]=E;Lm[E]=m;Li[E]=i;E++;}
 #define B(m,i) ((U)1<<id[m][i])
 /* cycle basis of window 0 by spanning tree on sites 0..G+G2-1 */
 int NS=G+G2; int par[64];for(int i=0;i<NS;i++)par[i]=i; U path[64];int comp[64];for(int i=0;i<NS;i++){path[i]=0;comp[i]=i;}
 int n=0;int nt[64];U cyc[64];
 for(int l=0;l<E;l++){int m=Lm[l],i=Li[l];if(m>=(i<3?G:G2))continue;int a=m,b=m+g[i];
  if(comp[a]!=comp[b]){U d=path[a]^path[b]^((U)1<<l);int cb=comp[b];for(int s=0;s<NS;s++)if(comp[s]==cb){comp[s]=comp[a];path[s]^=d;}}
  else{nt[n]=l;cyc[n]=((U)1<<l);n++;}}
 for(int k=0;k<n;k++){int l=nt[k];cyc[k]=((U)1<<l)^path[Lm[l]]^path[Lm[l]+g[Li[l]]];}
 u64 N=1ULL<<n;
 u64 sh[3];int np=0;
 for(int i=0;i<3;i++)for(int j=i+1;j<3;j++){U p=B(0,i)^B(g[i],j)^B(g[j],i)^B(0,j);u64 s=0;for(int k=0;k<n;k++)if(p>>nt[k]&1)s|=1ULL<<k;U c=0;for(int k=0;k<n;k++)if(s>>k&1)c^=cyc[k];if(c!=p){printf("BAD\n");return 1;}sh[np++]=s;}
 /* map: S' in window1 (coordinates same relative) -> index in window0 */
 u64 mp[64];U newp[64];
 for(int k=0;k<n;k++){U c=0;for(int l=0;l<E;l++)if(cyc[k]>>l&1){c^=B(Lm[l]+1,Li[l]);}
  U A=0;for(int i=0;i<3;i++)if(c&B(G,i))A^=B(0,i)^B(g[i],3)^B(G,i)^B(0,3);
  U d=c^A;u64 s=0;for(int q=0;q<n;q++)if(d>>nt[q]&1)s|=1ULL<<q;U e=0;for(int q=0;q<n;q++)if(s>>q&1)e^=cyc[q];if(e!=d){printf("BADMAP\n");return 1;}mp[k]=s;}
 int lo=n/2;u64 *T1=malloc(8ULL<<lo),*T2=malloc(8ULL<<(n-lo));T1[0]=T2[0]=0;
 u64 mq[64];for(int k=0;k<n;k++){mq[k]=mp[k];for(int i=0;i<3;i++)if(cyc[k]&B(G-1,i))mq[k]|=1ULL<<(60+i);}
 for(int k=0;k<lo;k++)for(u64 x=0;x<(1ULL<<k);x++)T1[x|1ULL<<k]=T1[x]^mq[k];for(int k=0;k<n-lo;k++)for(u64 x=0;x<(1ULL<<k);x++)T2[x|1ULL<<k]=T2[x]^mq[lo+k];
 double*v=malloc(8*N),*w=malloc(8*N),*o=malloc(8*N);
 unsigned char*len=malloc(N);{U cur=0;len[0]=0;for(u64 q=1;q<N;q++){int b=__builtin_ctzll(q);cur^=cyc[b];len[q^(q>>1)]=popc(cur);}}
 for(int a=7;a<ac;a++){double t=atof(av[a]),pw[4]={1,t,t*t,t*t*t},lp[129];lp[0]=1;for(int i=1;i<129;i++)lp[i]=lp[i-1]*pow(t,.7);
  for(u64 x=0;x<N;x++)v[x]=lp[len[x]]; double best=1e9,low=0;
  for(int st=0;st<steps;st+=G){memcpy(o,v,8*N);double tot=0;
   for(int z=0;z<G;z++){
    for(int p=0;p<3;p++){u64 s=sh[p],top=1ULL<<(63-__builtin_clzll(s));double tp=(plant&&p==0)?2*t:t;for(u64 b=0;b<N;b+=2*top)for(u64 x=b;x<b+top;x++){u64 y=x^s;double X=v[x],Y=v[y];v[x]=X+tp*Y;v[y]=Y+tp*X;}}
    const u64 mk=(1ULL<<60)-1;double p8[8]={1,t,t,t*t,t,t*t,t*t,t*t*t};for(u64 h=0;h<(1ULL<<(n-lo));h++){u64 q=T2[h];double*wh=w+(h<<lo);for(u64 x=0;x<(1ULL<<lo);x++){u64 z1=q^T1[x];wh[x]=p8[z1>>60]*v[z1&mk];}}
    double*r=v;v=w;w=r;}
   double hi=0,l=1e300;for(u64 x=0;x<N;x++){double r=v[x]/o[x];if(r>hi)hi=r;if(r<l)l=r;}
   double c=1/v[0];for(u64 x=0;x<N;x++)v[x]*=c; hi=log(hi)/G/6;l=log(l)/G/6;if(hi<best)best=hi;(void)l;}
  /* relative rounding per G steps below 100*G*2^-53 < 2e-13 */ printf("dim 2^%d t %.6f psi <= %.12f\n",n,t,best+1e-12);fflush(stdout);}
}
