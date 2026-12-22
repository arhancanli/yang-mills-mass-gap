/* Program B. The same maximum by another enumeration: links split into {+1,-1,+2,-2} and {+3,-3,+4,-4}; eight corners inside the groups (21 x 21 classes),
   sixteen corners across, given link by link. No symmetry is used across the groups. Input and meaning as in star_max_a.c; only the table is computed elsewhere.
   Prints the largest 4 A(G)/|G|. */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
static double T[4096];static int D[81][4],HM[81],AM[81];
static int canon(int x){int d[4];for(int i=0;i<4;i++)d[i]=D[x][i]; /* corner (1s,2u) at position s+2u; group: s flip, u flip, swap */
 for(int a=0;a<2;a++)for(int b=0;b<2;b++)for(int w=0;w<2;w++){int y=0,p=1;for(int k=0;k<4;k++,p*=3){int s=k&1,u=k>>1;if(w){int q=s;s=u;u=q;}s^=a;u^=b;y+=p*d[s+2*u];}if(y<x)return 0;}return 1;}
int main(){double lt,lp,ld,aH,aD,aX,be,P,lr,eta;if(scanf("%lf%lf%lf%lf%lf%lf%lf%lf%lf%lf",&lt,&lp,&ld,&aH,&aD,&aX,&be,&P,&lr,&eta)!=10)return 1;for(int i=0;i<4096;i++)if(scanf("%lf",T+i)!=1)return 1;
 for(int x=0;x<81;x++){int y=x;HM[x]=AM[x]=0;for(int i=0;i<4;i++){D[x][i]=y%3;y/=3;if(D[x][i])AM[x]|=1<<i;if(D[x][i]==1)HM[x]|=1<<i;}}
 static int L2[2][81],n2[2];static int Lm[2][16][81],nm[2][16];for(int x=0;x<81;x++){int p=__builtin_popcount(HM[x])&1;L2[p][n2[p]++]=x;Lm[p][HM[x]][nm[p][HM[x]]++]=x;}
 double best=-1e9;long cnt=0;double tab[9][5];
 for(int d=0;d<9;d++)for(int o=0;o<5;o++){int in=d*(d-1)/2-o;double m=3*d;if((6*d-in)/2.<m)m=(6*d-in)/2.;if(m>8)m=8;tab[d][o]=-.5*log1p(-m*P)+.5*d*lr+be*(6*d-2*in);}
 for(int a=0;a<81;a++)if(canon(a))for(int c=0;c<81;c++)if(canon(c)){
  /* first group links: 0:+1 1:-1 2:+2 3:-2 ; corner (1s,2u)=D[a][s+2u]; second group likewise with 3,4 and c */
  int hv[4],av[4],ph=0,hc=0,ac[4]={0};for(int s=0;s<2;s++){hv[s]=(D[a][s]==1)+(D[a][s+2]==1);av[s]=(D[a][s]>0)+(D[a][s+2]>0);hv[2+s]=(D[a][2*s]==1)+(D[a][2*s+1]==1);av[2+s]=(D[a][2*s]>0)+(D[a][2*s+1]>0);}
  for(int s=0;s<2;s++){int h3=(D[c][s]==1)+(D[c][s+2]==1),h4=(D[c][2*s]==1)+(D[c][2*s+1]==1);ph|=(h3&1)<<s;ph|=(h4&1)<<(2+s);if(h3)hc|=1<<s;if(h4)hc|=4<<s;ac[s]=(D[c][s]>0)+(D[c][s+2]>0);ac[2+s]=(D[c][2*s]>0)+(D[c][2*s+1]>0);}
  for(int i0=0;i0<n2[hv[0]&1];i0++){int w0=L2[hv[0]&1][i0];for(int i1=0;i1<n2[hv[1]&1];i1++){int w1=L2[hv[1]&1][i1];for(int i2=0;i2<n2[hv[2]&1];i2++){int w2=L2[hv[2]&1][i2];int need=ph^HM[w0]^HM[w1]^HM[w2],p3=hv[3]&1;
   for(int i3=0;i3<nm[p3][need];i3++){int w[4]={w0,w1,w2,Lm[p3][need][i3]};
    int d=0,HF=0,ok=1,F=0,N=0,NH=0,NI=0;
    for(int l=0;l<4;l++){int k=av[l]+__builtin_popcount(AM[w[l]]);if(k==1){ok=0;break;}if(k){d++;F|=1<<l;}if(hv[l]||HM[w[l]])HF|=1<<l;}if(!ok)continue;
    for(int r=0;r<4;r++){int k=ac[r],h=hc>>r&1;for(int l=0;l<4;l++){k+=D[w[l]][r]>0;h|=D[w[l]][r]==1;}if(k==1){ok=0;break;}if(k){d++;F|=16<<r;}if(h)HF|=16<<r;}if(!ok||!d)continue;
    int op=((F&3)==3)+((F&12)==12)+((F&48)==48)+((F&192)==192),mm=0;int lab[8][8];
    #define SET(x,y,val) {int q=val;if(q==1)NH++;else if(q==2)NI++;else if((HF>>(x)&1)&&(HF>>(y)&1)){q=3;mm++;}lab[x][y]=q;}
    for(int s=0;s<2;s++)for(int u=0;u<2;u++){SET(s,2+u,D[a][s+2*u]);SET(4+s,6+u,D[c][s+2*u]);}
    for(int l=0;l<4;l++)for(int r=0;r<4;r++)SET(l,4+r,D[w[l]][r]);
    N=NH+NI;double S=0;for(int s=0;s<16;s++){int l1=s&1,l2=2+(s>>1&1),l3=4+(s>>2&1),l4=6+(s>>3&1);S+=T[lab[l1][l2]+4*lab[l1][l3]+16*lab[l1][l4]+64*lab[l2][l3]+256*lab[l2][l4]+1024*lab[l3][l4]];}
    cnt++;double A0=S*eta/16-(NH*lt+NI*lp)/4+tab[d][op]+aX*(d*(d-1)/2-op-N-mm);
    if(4*(A0+mm*(aD>aH?aD:aH)+NI*(lp-ld)/4)<=best*N)continue;   /* cannot raise the maximum */
    int adj[8]={0};for(int x=0;x<8;x++)adj[x]=1<<x;for(int x=0;x<8;x++)for(int y=x+1;y<8;y++)if(x/2!=y/2&&lab[x][y]==1){adj[x]|=1<<y;adj[y]|=1<<x;}
    for(int r=0;r<3;r++)for(int x=0;x<8;x++){int u=0;for(int y=0;y<8;y++)if(adj[x]>>y&1)u|=adj[y];adj[x]=u;}
    for(int x=0;x<8;x++)for(int y=x+1;y<8;y++)if(x/2!=y/2){if(lab[x][y]==3)A0+=(adj[x]>>y&1)?aH:aD;if(lab[x][y]==2&&(HF>>x&1)&&(HF>>y&1))A0+=(lp-ld)/4;}
    A0*=4./N;if(A0>best)best=A0;}}}}}
 printf("LOGRHO %.12f types %ld\n",best,cnt);}
