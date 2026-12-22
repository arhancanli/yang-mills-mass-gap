/* Referee: heat bath for 4D Z2 gauge theory with weight prod(1+t s_p) on L^4. A link e is touched by the random even set with probability
   1 - <prod_{p at e} 1/(1+t s_p)>. Compare with the bound h of Lemma 4. Also P_p = <p in H> = <t s_p/(1+t s_p)>. usage: z2_touch L t sweeps seed */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
static uint64_t x[2];static double U(){uint64_t a=x[0],b=x[1],r=a+b;b^=a;x[0]=((a<<24)|(a>>40))^b^(b<<16);x[1]=(b<<37)|(b>>27);return (r>>11)*0x1p-53;}
int L;signed char*s;int V,*nb;
int main(int c,char**a){L=atoi(a[1]);double t=atof(a[2]);long n=atol(a[3]);x[0]=atoi(a[4])*0x9E3779B97F4A7C15ULL;x[1]=88172645463325252ULL;V=L*L*L*L;s=malloc(4*V);nb=malloc(8*V*sizeof(int));
 for(int i=0;i<4*V;i++)s[i]=1;int st[4]={1,L,L*L,L*L*L};for(int v=0;v<V;v++)for(int i=0;i<4;i++){int k=(v/st[i])%L;nb[8*v+i]=v+((k+1)%L-k)*st[i];nb[8*v+4+i]=v+((k+L-1)%L-k)*st[i];}
 double K=atanh(t),A=0,A2=0,B=0;long m=0;int nbk=50;double bs=0;long bc=0,per=(n-n/10)*4L*V/nbk,bi=0;double bm[64];
 for(long k=0;k<n;k++)for(int v=0;v<V;v++)for(int i=0;i<4;i++){int l=4*v+i,ss=0;int p6[6],q=0;
   for(int j=0;j<4;j++)if(j!=i){int w=nb[8*v+4+j];int f=s[4*nb[8*v+i]+j]*s[4*nb[8*v+j]+i]*s[4*v+j];int g=s[4*w+i]*s[4*nb[8*w+i]+j]*s[4*w+j];p6[q++]=f;p6[q++]=g;ss+=f+g;}
   if(k>=n/10){/* exact average over the link itself, given its six staples */double wp=exp(K*ss),wm=exp(-K*ss),fp=1,fm=1,gp=0,gm=0;for(int j=0;j<6;j++){fp/=1+t*p6[j];fm/=1-t*p6[j];gp+=t*p6[j]/(1+t*p6[j]);gm+=-t*p6[j]/(1-t*p6[j]);}
     double y=1-(wp*fp+wm*fm)/(wp+wm);A+=y;B+=(wp*gp+wm*gm)/(wp+wm)/6;m++;bs+=y;if(++bc==per&&bi<nbk){bm[bi++]=bs/bc;bs=0;bc=0;}}
   s[l]=U()<1/(1+exp(-2*K*ss))?1:-1;}
 double e=0;for(int i=0;i<bi;i++)e+=(bm[i]-A/m)*(bm[i]-A/m);e=sqrt(e/bi/(bi-1));
 printf("L=%d t=%.3f: touched %.6f +- %.6f, P_p %.6f, 3 P_p %.6f, leading order 12 t^6 = %.6f\n",L,t,A/m,e,B/m,3*B/m,12*pow(t,6));}
