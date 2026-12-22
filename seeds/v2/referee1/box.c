/* Referee: log Z (normalised weights) of a box with sides, free or periodic directions, centre twists, by integration in the coupling.
   usage: box D L.. open(bit mask of free directions) twist(bit mask over planes (0,1),(0,2),(1,2),(0,3),(1,3),(2,3)) b updates seed ; prints log Z, error, number of plaquettes */
#include "su2.h"
#define MS 256
static int D,L[4],V,nb[MS][4],pv[MS][4];static Q U[MS][4];static signed char G[MS*6];static const double RX[6]={-0.932469514203152,-0.661209386466265,-0.238619186083197,0.238619186083197,0.661209386466265,0.932469514203152},RW[6]={0.171324492379170,0.360761573048139,0.467913934572691,0.467913934572691,0.360761573048139,0.171324492379170};
static double RT[20002];static inline double R(double k){double x=k*1000;int i=(int)x;if(i>=20000)return ratio(k);x-=i;return RT[i]*(1-x)+RT[i+1]*x;}
static int pl(int m,int n){if(m>n){int t=m;m=n;n=t;}return n*(n-1)/2+m;}
int main(int c,char**w){(void)c;int a=1;D=atoi(w[a++]);V=1;for(int i=0;i<D;i++){L[i]=atoi(w[a++]);V*=L[i];}int op=atoi(w[a++]),tw=atoi(w[a++]);double b=atof(w[a++]);double up=atof(w[a++]);long sd=atol(w[a++]);
  for(int i=0;i<=20001;i++)RT[i]=ratio(i/1000.);int X[MS][4];for(int v=0;v<V;v++){int t=v;for(int i=0;i<D;i++){X[v][i]=t%L[i];t/=L[i];}}
  for(int v=0;v<V;v++){int st=1;for(int i=0;i<D;i++){nb[v][i]=X[v][i]==L[i]-1?v-st*(L[i]-1):v+st;st*=L[i];}}for(int v=0;v<V;v++)for(int i=0;i<D;i++)pv[nb[v][i]][i]=v;
  int np=D*(D-1)/2,nm=0;for(int v=0;v<V;v++)for(int n=1;n<D;n++)for(int m=0;m<n;m++){int p=v*np+pl(m,n);G[p]=1;if((op>>m&1&&X[v][m]==L[m]-1)||(op>>n&1&&X[v][n]==L[n]-1))G[p]=0;if((tw>>pl(m,n)&1)&&X[v][m]==0&&X[v][n]==0)G[p]=-G[p];nm+=G[p]!=0;}
  double tot=0,var=0,sh=0;for(int i=0;i<6;i++)sh+=RW[i]*(1+RX[i]+.1);
  for(int nd=0;nd<6;nd++){double s=b*(1+RX[nd])/2,wt=b*RW[nd]/2;long N=(long)(up/(V*D)*RW[nd]*(1+RX[nd]+.1)/sh);if(N<4000)N=4000;seed(sd*1000+nd);for(int v=0;v<V;v++)for(int m=0;m<D;m++)U[v][m]=haar();
    double bin=0,s1=0,s2=0;int nn=0;long BL=N/50;for(long it=-(N/20+50);it<BL*50;it++){double e=0;
      for(int v=0;v<V;v++)for(int m=0;m<D;m++){Q A={0,0,0,0};
        for(int n=0;n<D;n++)if(n!=m){int q=pl(m,n);double g=G[v*np+q];if(g){int x=nb[v][m],y=nb[v][n];Q t=mul(mul(U[x][n],inv(U[y][m])),inv(U[v][n]));A.a+=g*t.a;A.b+=g*t.b;A.c+=g*t.c;A.d+=g*t.d;}
          int d=pv[v][n],h=nb[d][m];g=G[d*np+q];if(g){Q t=mul(mul(inv(U[h][n]),inv(U[d][m])),U[d][n]);A.a+=g*t.a;A.b+=g*t.b;A.c+=g*t.c;A.d+=g*t.d;}}
        double k=sqrt(A.a*A.a+A.b*A.b+A.c*A.c+A.d*A.d);e+=k*R(s*k);Q B={s*A.a,s*A.b,s*A.c,s*A.d};U[v][m]=bath(B);if((it&511)==0){Q*u=&U[v][m];double z=1/sqrt(u->a*u->a+u->b*u->b+u->c*u->c+u->d*u->d);u->a*=z;u->b*=z;u->c*=z;u->d*=z;}}
      if(it>=0){bin+=e/4;if((it+1)%BL==0){bin/=BL;s1+=bin;s2+=bin*bin;nn++;bin=0;}}}
    s1/=nn;s2/=nn;tot+=wt*(s1-nm*ratio(s));var+=wt*wt*(s2-s1*s1)/(nn-1);}
  printf("%.6f %.6f %d\n",tot,sqrt(var),nm);return 0;}
