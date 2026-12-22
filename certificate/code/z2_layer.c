/* Program A.  Upper bound for the largest eigenvalue of the layer matrix M of 4D Z2 gauge theory on
   (a x b x c) x (long), written on mod-2 one-cycles S of the slice:
      (M v)(S) = tau^|S| * sum_{A set of spatial plaquettes} tau^|A| v(S + dA) = tau^|S| [prod_p (1 + tau shift_{dp}) v](S).
   All numbers are >= 0 and only added and multiplied, so rounding is a relative error.
   Collatz-Wielandt: for every v > 0, lambda_max(M) <= max_S (Mv)(S)/v(S).
   usage: z2_layer a b c iters plant tau1 tau2 ...   (plant=0 normal; plant=1: one plaquette factor uses 2*tau, must change the value) */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
typedef uint64_t u64;
int L[3];
int site(int x,int y,int z){return (x%L[0])+L[0]*((y%L[1])+L[1]*(z%L[2]));}
int main(int ac,char**av){
  for(int i=0;i<3;i++)L[i]=atoi(av[1+i]);
  int it=atoi(av[4]),plant=atoi(av[5]); int V=L[0]*L[1]*L[2],E=3*V;
  u64 bd[64]; int xs[64][2]; /* link id = 3*site+dir */
  u64 pl[256]; int np=0;
  for(int z=0;z<L[2];z++)for(int y=0;y<L[1];y++)for(int x=0;x<L[0];x++){
    int s=site(x,y,z); int n[3]={site(x+1,y,z),site(x,y+1,z),site(x,y,z+1)};
    for(int d=0;d<3;d++){xs[3*s+d][0]=s;xs[3*s+d][1]=n[d];}
    for(int d=0;d<3;d++)for(int e=d+1;e<3;e++)
      pl[np++]=(1ULL<<(3*s+d))^(1ULL<<(3*n[d]+e))^(1ULL<<(3*n[e]+d))^(1ULL<<(3*s+e));}
  /* cycle basis from a spanning tree */
  int comp[64]; for(int i=0;i<V;i++)comp[i]=i; int tree[64]={0};
  u64 path[64]; int par[64],pe[64],seen[64]={0},q[64],h=0,t=0; q[t++]=0;seen[0]=1;path[0]=0;
  while(h<t){int s=q[h++];for(int l=0;l<E;l++)for(int k=0;k<2;k++)if(xs[l][k]==s&&!seen[xs[l][1-k]]){int r=xs[l][1-k];seen[r]=1;path[r]=path[s]^(1ULL<<l);tree[l]=1;q[t++]=r;}}
  int n=0; u64 cyc[64]; int nt[64];
  for(int l=0;l<E;l++)if(!tree[l]){nt[n]=l;cyc[n++]=(1ULL<<l)^path[xs[l][0]]^path[xs[l][1]];}
  u64 N=1ULL<<n; /* coordinate i of a cycle = its value on non-tree link nt[i] */
  u64 sh[256]; for(int p=0;p<np;p++){sh[p]=0;for(int i=0;i<n;i++)if(pl[p]>>nt[i]&1)sh[p]|=1ULL<<i;
    u64 c=0;for(int i=0;i<n;i++)if(sh[p]>>i&1)c^=cyc[i]; if(c!=pl[p]){printf("BAD\n");return 1;}}
  unsigned char*len=malloc(N); u64 cur=0; len[0]=0; for(u64 g=1;g<N;g++){int b=__builtin_ctzll(g);cur^=cyc[b];len[g^(g>>1)]=__builtin_popcountll(cur);}
  double*v=malloc(N*8);
  for(int a=6;a<ac;a++){double tau=atof(av[a]); double pw[65];pw[0]=1;for(int i=1;i<65;i++)pw[i]=pw[i-1]*tau;
    for(u64 i=0;i<N;i++)v[i]=pw[len[i]]; double hi=0,lo=0; double*w=malloc(N*8);
    for(int k=0;k<it;k++){
      for(u64 i=0;i<N;i++)w[i]=v[i];
      for(int p=0;p<np;p++){double tp=(plant&&p==0)?2*tau:tau;u64 s=sh[p];u64 top=1ULL<<(63-__builtin_clzll(s));
        for(u64 i=0;i<N;i++)if(!(i&top)){u64 j=i^s;double x=w[i],y=w[j];w[i]=x+tp*y;w[j]=y+tp*x;}}
      hi=0;lo=1e300;for(u64 i=0;i<N;i++){w[i]*=pw[len[i]];double r=w[i]/v[i];if(r>hi)hi=r;if(r<lo)lo=r;}
      double m=w[0];for(u64 i=0;i<N;i++)v[i]=w[i]/m;
    }
    free(w);
    /* relative rounding: < (3*np+80)*2^-52 per entry, including powers of tau; add 1e-12 */
    double up=hi*(1+1e-12);
    printf("%d%d%d dim 2^%d np %d tau %.6f lambda in [%.12f, %.12f] psi_hat per plaquette %.9f\n",L[0],L[1],L[2],n,np,tau,lo,up,log(up)/(6.0*V));fflush(stdout);
  }
}
