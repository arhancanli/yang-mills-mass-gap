// Second route to P: P(b) = int_0^b ( <S>_{two tori of time side L} - <S>_{torus of time side 2L} ) db'. usage: bpath ds n L b ntherm nmeas nodes seed
#include "lat.h"
static void sweep(int or){for(int s=0;s<NS;s++)for(int l=0;l<V*ds;l++)UU(s,l/ds,l%ds)=prop(stU(s,l/ds,l%ds),or,UU(s,l/ds,l%ds));for(int l=0;l<NS;l++)for(int v=0;v<V;v++)GG(l,v)=prop(stG(l,v),or,GG(l,v));}
static double act(void){double t=0;for(int s=0;s<NS;s++)for(int v=0;v<V;v++)for(int i=0;i<ds;i++)for(int j=i+1;j<ds;j++)t+=mul(mul(UU(s,v,i),UU(s,up[v][i],j)),dg(mul(UU(s,v,j),UU(s,up[v][j],i)))).a;
 for(int l=0;l<NS;l++)for(int k=0;k<2;k++){double w;int q=tg(l,k,&w);if(q>=0&&w>0)for(int v=0;v<V;v++)for(int i=0;i<ds;i++)t+=w*mul(mul(UU(l,v,i),GG(l,up[v][i])),dg(mul(GG(l,v),UU(q,v,i)))).a;}return t;}
int main(int c,char**a){if(c<9)return 1;ds=atoi(a[1]);n=atoi(a[2]);L=atoi(a[3]);double b1=atof(a[4]);int nt=atoi(a[5]),nm=atoi(a[6]),nd=atoi(a[7]);geom();seed(33331ULL*atoi(a[8])+7);double I=0,E=0;
 for(int i=0;i<nd;i++){double x=cos(M_PI*(i+.75)/(nd+.5)),pp=1;for(int it=0;it<50;it++){double p0=1,p1=x;for(int k=2;k<=nd;k++){double p2=((2*k-1)*x*p1-(k-1)*p0)/k;p0=p1;p1=p2;}pp=nd*(x*p1-p0)/(x*x-1);x-=p1/pp;}
  double w=b1/((1-x*x)*pp*pp);b=b1*(1+x)/2;double f=0;for(int g=1;g>=0;g--){lam=g;for(int t=0;t<nt;t++){sweep(0);sweep(1);}double bm[10]={0},m=0,v=0;int q=nm/10;for(int t=0;t<10*q;t++){sweep(0);sweep(1);bm[t/q]+=act()/q;}for(int t=0;t<10;t++)m+=bm[t]/10;for(int t=0;t<10;t++)v+=(bm[t]-m)*(bm[t]-m)/90;f+=g?m:-m;E+=w*w*v;}
  I+=w*f;printf("node b %.4f dS %.4f\n",b,f);}
 printf("RESULT bpath ds %d n %d L %d b %.4f nmeas %d nodes %d: P %.5f +- %.5f\n",ds,n,L,b1,nm,nd,I,sqrt(E));return 0;}
