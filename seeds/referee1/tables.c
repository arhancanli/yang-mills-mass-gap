/* Referee program 3 (from scratch): label sets on the torus 2^D. Method: every label set = one element of the cycle space (odd
   labels) + even increments. Dimension of the invariants by exact quadrature of (2/pi) sin^2 prod chi_n. Bound for sup sum |s|^2:
   prod dim * prod_l (n_l+1) / prod_{two-valent v} (n_v+1) * (n+1) for each chain with an even number of links * (n+1)^2 per closed chain.
   usage: tables D EMAX ; prints flux-class E a1..a6 states bound, as enum.c does, sorted later */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
int D,EM,NV,NL,A0[24],B0[24],DM[24],SL[24],n[24],F[24]; typedef struct{int k[8];long long mu,su;}R;R tab[4000];int nt;
static double ch[16][64],ws[64];static short memo[1<<21];
static long dimv(int v){int h[13]={0},deg=0,sum=0;for(int l=0;l<NL;l++)if(n[l]&&(A0[l]==v||B0[l]==v)){h[n[l]]++;deg++;sum+=n[l];}
  if(!deg)return 1;if(sum&1)return 0;double s=0;for(int i=0;i<64;i++){double p=ws[i];for(int k=1;k<13;k++)for(int j=0;j<h[k];j++)p*=ch[k][i];s+=p;}long r=lround(s);if(fabs(s-r)>1e-6)exit(3);return r;}
static int fnd(int*p,int x){while(p[x]!=x)x=p[x];return x;}
static void leaf(int E){long long mu=1;int p[24],val[8]={0};for(int v=0;v<NV;v++){long d=dimv(v);if(!d)return;mu*=d;}
  for(int l=0;l<NL;l++){p[l]=l;if(n[l]){val[A0[l]]++;val[B0[l]]++;}}
  double su=mu;int tv[24]={0};
  for(int l=0;l<NL;l++)if(n[l])su*=n[l]+1;
  for(int v=0;v<NV;v++)if(val[v]==2){int a=-1,b=-1;for(int l=0;l<NL;l++)if(n[l]&&(A0[l]==v||B0[l]==v)){if(a<0)a=l;else b=l;}if(n[a]!=n[b])exit(4);su/=n[a]+1;int x=fnd(p,a),y=fnd(p,b);if(x!=y){p[x]=y;tv[y]+=tv[x]+1;}else tv[y]++;}
  int cnt[24]={0};for(int l=0;l<NL;l++)if(n[l])cnt[fnd(p,l)]++;
  for(int l=0;l<NL;l++)if(cnt[l]){int f=n[l]+1;if(tv[l]==cnt[l])su*=f*f;else if(cnt[l]%2==0)su*=f;}
  int k[8]={0},c=0,fl[3]={0,0,0};for(int l=0;l<NL;l++)if(n[l]){k[1+n[l]]++;if(!SL[l])fl[DM[l]]^=n[l]&1;}for(int i=0;i<D;i++)c+=fl[i];k[0]=c;k[1]=E;
  int i=0;for(;i<nt;i++)if(!memcmp(tab[i].k,k,sizeof k))break;if(i==nt){memcpy(tab[i].k,k,sizeof k);nt++;}tab[i].mu+=mu;tab[i].su+=llround(su);}
static void add(int l,int left,int E){if(l==NL||left==0){leaf(E);return;}for(int j=0;j<=left;j++){n[l]+=2*j;if(n[l]<=6||1)add(l+1,left-j,E+2*j);n[l]-=2*j;}}
int main(int c,char**w){(void)c;(void)memo;D=atoi(w[1]);EM=atoi(w[2]);NV=1<<D;for(int m=0;m<D;m++)for(int v=0;v<NV;v++){A0[NL]=v;B0[NL]=v^1<<m;DM[NL]=m;SL[NL]=v>>m&1;NL++;}
  for(int i=0;i<64;i++){double t=M_PI*(i+.5)/64;ws[i]=2./64*sin(t)*sin(t);for(int k=0;k<16;k++)ch[k][i]=sin((k+1)*t)/sin(t);}
  /* cycle space: all odd sets with even degree, by brute force over 2^NL for D=2 and by meeting in the middle for D=3 */
  if(D==2){for(int x=0;x<1<<NL;x++){int d=0;for(int l=0;l<NL;l++)if(x>>l&1)d^=1<<A0[l]^1<<B0[l];if(d)continue;int q=__builtin_popcount(x);if(q>EM)continue;for(int l=0;l<NL;l++)n[l]=x>>l&1;add(0,(EM-q)/2,q);}}
  else{static int*L[256];static int sz[256];for(int i=0;i<256;i++)L[i]=malloc(4096*4*4);
    for(int x=0;x<4096;x++){int d=0;for(int l=0;l<12;l++)if(x>>l&1)d^=1<<A0[l]^1<<B0[l];L[d][sz[d]++]=x;}
    long cyc=0;for(int y=0;y<4096;y++){int d=0;for(int l=0;l<12;l++)if(y>>l&1)d^=1<<A0[12+l]^1<<B0[12+l];for(int i=0;i<sz[d];i++){int x=L[d][i]|y<<12;cyc++;int q=__builtin_popcount(x);if(q>EM)continue;for(int l=0;l<NL;l++)n[l]=x>>l&1;add(0,(EM-q)/2,q);}}
    fprintf(stderr,"cycle space %ld\n",cyc);}
  for(int k=0;k<nt;k++){for(int i=0;i<8;i++)printf("%d ",tab[k].k[i]);printf("%lld %lld\n",tab[k].mu,tab[k].su);}return 0;}
