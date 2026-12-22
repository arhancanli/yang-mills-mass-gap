/* Referee: log Z of a periodic 3D or 4D box (normalised), by integrating N_p (<tr U_p/2> - u(b)) from b0 to b (Simpson, even number of steps).  Prints the difference log Z(b) - log Z(b0).
   usage: boxref3 b0 b steps sweeps seed L1 L2 L3 [L4] */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
typedef struct{double a,b,c,d;}Q;static uint64_t s[2];static inline double rn(void){uint64_t x=s[0],y=s[1];s[0]=y;x^=x<<23;s[1]=x^y^(x>>17)^(y>>26);return ((s[1]+y)>>11)*0x1.0p-53;}
static inline Q mul(Q x,Q y){Q r={x.a*y.a-x.b*y.b-x.c*y.c-x.d*y.d,x.a*y.b+x.b*y.a+x.c*y.d-x.d*y.c,x.a*y.c-x.b*y.d+x.c*y.a+x.d*y.b,x.a*y.d+x.b*y.c-x.c*y.b+x.d*y.a};return r;}
static inline Q cj(Q x){Q r={x.a,-x.b,-x.c,-x.d};return r;}
static Q U[256][4];static int up[256][4],dn[256][4],D,N;
static double bes(int n,double x){double t=1,r=0;for(int k=1;k<=n;k++)t*=x/2/k;for(int k=0;k<40;k++){r+=t;t*=x*x/4/((k+1.)*(k+1+n));}return r;}
static void upd(int v,int k,double b){Q A={0,0,0,0};for(int j=0;j<D;j++)if(j!=k){int w=up[v][k];Q p=mul(mul(U[w][j],cj(U[up[v][j]][k])),cj(U[v][j]));A.a+=p.a;A.b+=p.b;A.c+=p.c;A.d+=p.d;int d=dn[v][j],e=dn[w][j];p=mul(mul(cj(U[e][j]),cj(U[d][k])),U[d][j]);A.a+=p.a;A.b+=p.b;A.c+=p.c;A.d+=p.d;}
  double k0=sqrt(A.a*A.a+A.b*A.b+A.c*A.c+A.d*A.d),bk=b*k0,x,q=exp(-2*bk);do{double r=rn();x=1+log(q+r*(1-q))/bk;}while(rn()>sqrt(fmax(0,1-x*x)));double z=2*rn()-1,f=2*M_PI*rn(),r=sqrt(1-x*x),h=sqrt(1-z*z);Q X={x,r*h*cos(f),r*h*sin(f),r*z},V={A.a/k0,-A.b/k0,-A.c/k0,-A.d/k0};U[v][k]=mul(X,V);}
int main(int c,char**a){double b0=atof(a[1]),b1=atof(a[2]);int st=atoi(a[3]);long n=atol(a[4]);s[0]=atol(a[5])*0x9e3779b97f4a7c15ULL+1;s[1]=0x123456789abcdefULL;int L[4]={1,1,1,1};D=c-6;N=1;for(int i=0;i<D;i++){L[i]=atoi(a[6+i]);N*=L[i];}
  for(int v=0;v<N;v++){int x[4],r=v;for(int i=0;i<D;i++){x[i]=r%L[i];r/=L[i];}int m=1;for(int i=0;i<D;i++){up[v][i]=v+((x[i]+1)%L[i]-x[i])*m;dn[v][i]=v+((x[i]+L[i]-1)%L[i]-x[i])*m;m*=L[i];}for(int k=0;k<D;k++){Q r={1,0,0,0};U[v][k]=r;}}
  int Np=N*D*(D-1)/2;double I=0,E=0,h=(b1-b0)/st;for(int i=b0>0?0:1;i<=st;i++){double b=b0+i*h,S=0,S2=0;long nb=0;double B=0;for(long t=-500;t<n;t++){for(int v=0;v<N;v++)for(int k=0;k<D;k++)upd(v,k,b);if(t<0)continue;double m=0;for(int v=0;v<N;v++)for(int j=0;j<D;j++)for(int k=j+1;k<D;k++)m+=mul(mul(U[v][j],U[up[v][j]][k]),mul(cj(U[up[v][k]][j]),cj(U[v][k]))).a;B+=m;if((t+1)%200==0){B/=200;S+=B;S2+=B*B;nb++;B=0;}}
    double m=S/nb,e=sqrt((S2/nb-m*m)/(nb-1)),w=(i==st||i==0?1:i%2?4:2)*h/3;I+=w*(m-Np*bes(2,b)/bes(1,b));E+=w*w*e*e;}
  printf("box");for(int i=0;i<D;i++)printf(" %d",L[i]);printf("  log Z(%.3f) - log Z(%.3f) = %.5f (%.5f)\n",b1,b0,I,sqrt(E));return 0;}
