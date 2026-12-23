// Electric flux: Z_z/Z_0 on the torus of time side L (two independent copies, lam=1). The time plaquettes (t,i) at x_i=0 in one layer get weight w, w from 1 to -1:
// log Z_z/Z_0 = - int_{-1}^{1} b <S_plane>_w dw, for z = (1), (1,1), (1,1,1) in the first directions (w moved in all chosen directions together).
// usage: twist ds n L b ntherm nmeas nodes seed
#include "lat.h"
static void sweep(int or){for(int s=0;s<NS;s++)for(int l=0;l<V*ds;l++)UU(s,l/ds,l%ds)=prop(stU(s,l/ds,l%ds),or,UU(s,l/ds,l%ds));for(int l=0;l<NS;l++)for(int v=0;v<V;v++)GG(l,v)=prop(stG(l,v),or,GG(l,v));}
static double plane(int k){double t=0;int p[3]={1,n,n*n};for(int l=0;l<NS;l+=L){int top=(L==1)?0:l+1;for(int i=0;i<k;i++)for(int v=0;v<V;v++)if((v/p[i])%n==0){Q B=mul(mul(dg(GG(l,v)),UU(l,v,i)),GG(l,up[v][i])),A=UU(top,v,i);t+=B.a*A.a+B.x*A.x+B.y*A.y+B.z*A.z;}}return b*t/2;}
int main(int c,char**a){if(c<9)return 1;ds=atoi(a[1]);n=atoi(a[2]);L=atoi(a[3]);b=atof(a[4]);int nt=atoi(a[5]),nm=atoi(a[6]),nd=atoi(a[7]);geom();lam=1;seed(900007ULL*atoi(a[8])+(uint64_t)(b*1e5));
 double xg[64],wg[64];for(int i=0;i<nd;i++){double x=cos(M_PI*(i+.75)/(nd+.5)),pp=1;for(int it=0;it<50;it++){double p0=1,p1=x;for(int k=2;k<=nd;k++){double p2=((2*k-1)*x*p1-(k-1)*p0)/k;p0=p1;p1=p2;}pp=nd*(x*p1-p0)/(x*x-1);x-=p1/pp;}xg[i]=x;wg[i]=2/((1-x*x)*pp*pp);}
 double r[4]={1,1,1,1},e[4]={0};for(int k=1;k<=ds;k++){double I=0,E=0;for(int t=0;t<200;t++){sweep(0);sweep(1);}for(int j=0;j<nd;j++){for(int i=0;i<k;i++)tw[i]=xg[j];for(int t=0;t<nt;t++){sweep(0);sweep(1);}
   double bm[10]={0},m=0,v=0;int q=nm/10;for(int t=0;t<10*q;t++){sweep(0);sweep(1);bm[t/q]+=plane(k)/q;}for(int t=0;t<10;t++)m+=bm[t]/10;for(int t=0;t<10;t++)v+=(bm[t]-m)*(bm[t]-m)/90;I+=wg[j]*m;E+=wg[j]*wg[j]*v;}
  for(int i=0;i<k;i++)tw[i]=1;r[k]=exp(-I);e[k]=r[k]*sqrt(E);}
 int bin[4][4]={{1,0,0,0},{1,1,0,0},{1,2,1,0},{1,3,3,1}};double N=1<<ds,p0=0,ep=0;for(int k=0;k<=ds;k++){p0+=bin[ds][k]*r[k]/N;ep+=pow(bin[ds][k]*e[k]/N,2);}
 // p_e for charge with q nonzero components, and H2
 double h=0;for(int q=0;q<=ds;q++){double pe=0;for(int z=0;z<N;z++){int c1=0,sg=1;for(int i=0;i<ds;i++)if(z>>i&1){c1++;if(i<q)sg=-sg;}pe+=sg*r[c1]/N;}h+=bin[ds][q]*pe*pe;}
 printf("ds %d n %d L %d b %.4f Zz/Z0: %.5f(%.5f) %.5f(%.5f) %.5f(%.5f)  p0 %.5f +- %.5f  -log p0 %.5f  H2 %.5f\n",ds,n,L,b,r[1],e[1],r[2],e[2],r[3],e[3],p0,sqrt(ep),-log(p0),-log(h));return 0;}
