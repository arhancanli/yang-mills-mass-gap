/* W = A^T diag(w) B, A: p x n, B: p x m, row major.  Plain sums over the rows (blocks of 512), so every term passes at most p + p/512 + 4 roundings. */
#include <stdlib.h>
#include <string.h>
#pragma clang fp contract(fast)
void gram(const double*A,const double*B,const double*w,long p,long n,long m,double*W){
  memset(W,0,8*(size_t)n*m);if(!p||!n||!m)return;const long Q=512;double*a=malloc(8*Q*(n+4)),*b=malloc(8*Q*(m+8));
  for(long s=0;s<p;s+=Q){long q=p-s<Q?p-s:Q;
    for(long i=0;i<n;i+=4)for(long r=0;r<q;r++)for(int k=0;k<4;k++)a[i*q+r*4+k]=i+k<n?A[(s+r)*n+i+k]:0;
    for(long j=0;j<m;j+=8)for(long r=0;r<q;r++)for(int k=0;k<8;k++)b[j*q+r*8+k]=j+k<m?B[(s+r)*m+j+k]*w[s+r]:0;
    for(long i=0;i<n;i+=4)for(long j=0;j<m;j+=8){double c[4][8]={{0}};const double*x=a+i*q,*y=b+j*q;
      for(long r=0;r<q;r++,x+=4,y+=8)for(int k=0;k<4;k++)for(int l=0;l<8;l++)c[k][l]+=x[k]*y[l];
      for(int k=0;k<4&&i+k<n;k++)for(int l=0;l<8&&j+l<m;l++)W[(i+k)*m+j+l]+=c[k][l];}}
  free(a);free(b);}
