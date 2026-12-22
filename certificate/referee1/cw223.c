/* Referee: Collatz-Wielandt bound for the 2^25 layer matrix, own code. stdin: n np, the n basis cycles, the np shifts (coordinates). All additions of positive numbers. */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
int main(int c,char**a){int n,np;unsigned long long B[64],P[256];double t=atof(a[1]);int it=atoi(a[2]);if(scanf("%d %d",&n,&np)!=2)return 1;for(int i=0;i<n;i++)if(scanf("%llu",B+i)!=1)return 1;for(int i=0;i<np;i++)if(scanf("%llu",P+i)!=1)return 1;
 size_t N=1ULL<<n;double*v=malloc(8*N),*w=malloc(8*N),*D=malloc(8*N);double pw[65];pw[0]=1;for(int i=1;i<65;i++)pw[i]=pw[i-1]*t;
 uint64_t*S=malloc(8*N);S[0]=0;for(int i=0;i<n;i++)for(size_t k=0;k<(1ULL<<i);k++)S[k|1ULL<<i]=S[k]^B[i];for(size_t k=0;k<N;k++)D[k]=pw[__builtin_popcountll(S[k])];free(S);
 for(size_t k=0;k<N;k++)v[k]=1;double hi=0;
 for(int q=0;q<it;q++){for(size_t k=0;k<N;k++)w[k]=v[k];
  for(int p=0;p<np;p++){size_t h=P[p],lo=h&-h;for(size_t b=0;b<N;b+=2*lo)for(size_t k=b;k<b+lo;k++){double x=w[k],y=w[k^h];w[k]=x+t*y;w[k^h]=y+t*x;}}
  hi=0;for(size_t k=0;k<N;k++){w[k]*=D[k];double r=w[k]/v[k];if(r>hi)hi=r;}double m=1/w[0];for(size_t k=0;k<N;k++)v[k]=w[k]*m;}
 printf("slice 2x2x3, 2^%d cycles, %d plaquettes, %d steps: lambda_max <= %.12f\n",n,np,it,hi*(1+1e-13));return 0;}
