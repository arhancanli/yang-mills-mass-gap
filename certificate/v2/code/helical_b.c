/* Program B. The same free energy in SPIN space. A state is a function f of the holonomies y (one bit per basis cycle of the link window).
   Step: add the six plaquettes with base n, then average over the four links that leave (three bits modulo gauge):
     f'(y') = (1/8) sum_a prod_i (1 + t s(a_i)) prod_{i<j} (1 + t s(a_i+a_j+r_ij.y')) f(A y' + B a).   All numbers > 0.
   usage: helical_b g1 g2 g3 g4 steps plant t...   (g4 the largest) */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
typedef unsigned long long L; typedef unsigned __int128 W;
static int g[4],nl,at[80][4],from[320],dir[320];
static W bit(int m,int i){return (W)1<<at[m][i];}
static int parent[200];static W pot[200];
int main(int c,char**v){for(int i=0;i<4;i++)g[i]=atoi(v[1+i]);int G=g[3],H=g[2]>g[1]?g[2]:g[1];if(g[0]>H)H=g[0];if(H>=G)return 1;int steps=atoi(v[5]),plant=atoi(v[6]);
 for(int i=0;i<4;i++)for(int m=0;m<(i==3?H+1:G+1);m++){at[m][i]=nl;from[nl]=m;dir[nl]=i;nl++;}
 /* fundamental cycles of the window 0: breadth first potentials */
 int ns=G+H,n=0;for(int s=0;s<ns;s++)parent[s]=-1;static int q[200];int a0=0,b0=0;q[b0++]=0;parent[0]=0;static char tree[320];
 #define IN(l) (from[l]<(dir[l]==3?H:G))
 while(a0<b0){int s=q[a0++];for(int l=nl-1;l>=0;l--)if(IN(l)){int x=from[l],y=x+g[dir[l]];int o=x==s?y:y==s?x:-1;if(o>=0&&parent[o]<0){parent[o]=s;pot[o]=pot[s]^((W)1<<l);tree[l]=1;q[b0++]=o;}}}
 static W cy[64];static int co[64];for(int l=0;l<nl;l++)if(IN(l)&&!tree[l]){co[n]=l;cy[n]=((W)1<<l)^pot[from[l]]^pot[from[l]+g[dir[l]]];n++;}
 /* shifted basis (window 1) */
 static W cz[64];static int cs[64];for(int k=0;k<n;k++){cz[k]=0;for(int l=0;l<nl;l++)if(cy[k]>>l&1)cz[k]^=bit(from[l]+1,dir[l]);cs[k]=at[from[co[k]]+1][dir[co[k]]];}
 #define PL(i,j) (bit(0,i)^bit(g[i],j)^bit(g[j],i)^bit(0,j))
 L Ar[64],Br[64];for(int k=0;k<n;k++){W r=cy[k];Br[k]=0;for(int i=0;i<3;i++)if(cy[k]&bit(0,i)){Br[k]|=1ULL<<i;r^=PL(i,3);}Ar[k]=0;W e=0;for(int j=0;j<n;j++)if(r>>cs[j]&1){Ar[k]|=1ULL<<j;e^=cz[j];}if(e!=r){printf("BAD\n");return 1;}}
 L R3[3];int pi_[3][2]={{0,1},{0,2},{1,2}};for(int z=0;z<3;z++){W r=PL(pi_[z][0],pi_[z][1])^PL(pi_[z][0],3)^PL(pi_[z][1],3);R3[z]=0;W e=0;for(int j=0;j<n;j++)if(r>>cs[j]&1){R3[z]|=1ULL<<j;e^=cz[j];}if(e!=r){printf("BAD\n");return 1;}}
 L N=1ULL<<n,ofs[8];for(int a=0;a<8;a++){ofs[a]=0;for(int k=0;k<n;k++)if(__builtin_parityll(Br[k]&a))ofs[a]|=1ULL<<k;}
 int lo=n/2;L*T1=malloc(8ULL<<lo),*T2=malloc(8ULL<<(n-lo));
 for(int part=0;part<2;part++){L*T=part?T2:T1;int cnt=part?n-lo:lo,sh=part?lo:0;for(L x=0;x<(1ULL<<cnt);x++){L y=x<<sh,o=0;for(int k=0;k<n;k++)if(__builtin_parityll(Ar[k]&y))o|=1ULL<<k;for(int z=0;z<3;z++)if(__builtin_parityll(R3[z]&y))o|=1ULL<<(60+z);T[x]=o;}}
 double*f=malloc(8*N),*h=malloc(8*N),*o=malloc(8*N);const L mk=(1ULL<<60)-1;
 for(int u=7;u<c;u++){double t=atof(v[u]),wt[8][8];for(int r=0;r<8;r++)for(int a=0;a<8;a++){double w=.125;for(int i=0;i<3;i++)w*=(a>>i&1)?1-t:1+t;for(int z=0;z<3;z++){double tt=(plant&&z==0)?2*t:t;w*=((a>>pi_[z][0]^a>>pi_[z][1]^r>>z)&1)?1-tt:1+tt;}wt[r][a]=w;}
  for(L x=0;x<N;x++)f[x]=1;double best=1e9;
  for(int st=0;st<steps;st+=G){memcpy(o,f,8*N);
   for(int z=0;z<G;z++){for(L b=0;b<(1ULL<<(n-lo));b++){L tb=T2[b];double*H1=h+(b<<lo);for(L x=0;x<(1ULL<<lo);x++){L e=tb^T1[x];const double*w=wt[e>>60];e&=mk;double s=0;for(int a=0;a<8;a++)s+=w[a]*f[e^ofs[a]];H1[x]=s;}}double*r=f;f=h;h=r;}
   double hi=0;for(L x=0;x<N;x++){double r=f[x]/o[x];if(r>hi)hi=r;}double m=1/f[0];for(L x=0;x<N;x++)f[x]*=m;hi=log(hi)/G/6;if(hi<best)best=hi;}
  printf("dim 2^%d t %.6f psi <= %.12f\n",n,t,best+1e-12);fflush(stdout);}
}
