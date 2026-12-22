/* Referee: expectation values on the three-torus 2^3 in the Gibbs measure of the twisted weight W^(m) (heat bath, so errors are far below Haar sampling).
   usage: ov2 b mask(bit 0: plane xy, 1: xz, 2: yz) sweeps seed ; for each of the 6 orders P of the axes one line: name, then |mean| and error.
   A function is evaluated at a random translation; the sign that depends on the translation is removed by keeping the 8 translations apart. */
#include "su2.h"
#define F 30
static const char*nm[F]={"plaq","pp","p1","p2","LL","ad","dg","X","in_","pr","aa","par","DD","ab","aD","XX","X1","X2","aX","aY","DX","DY","cr","bent","corner","joined","fused","tt","stair","tt_t"};
static Q U[8][3];static double G[8][3];static inline int pl(int m,int n){return m+n-1;}
int main(int c,char**w){(void)c;double b=atof(w[1]);int tw=atoi(w[2]);long N=atol(w[3]);seed(atol(w[4])*77+tw);
  for(int v=0;v<8;v++)for(int n=1;n<3;n++)for(int m=0;m<n;m++)G[v][pl(m,n)]=((tw>>pl(m,n)&1)&&!(v>>m&1)&&!(v>>n&1))?-1:1;
  for(int v=0;v<8;v++)for(int m=0;m<3;m++)U[v][m]=haar();static const int PM[6][3]={{0,1,2},{1,0,2},{0,2,1},{2,0,1},{1,2,0},{2,1,0}};
  enum{NB=40};static double B[6][8][F],T1[6][8][F],T2[6][8][F];static long cn[6][8];static int nn[6][8];long BL=N/NB;const double q3=1/sqrt(3.);
  for(long it=-2000;it<BL*NB;it++){
    for(int v=0;v<8;v++)for(int m=0;m<3;m++){Q A={0,0,0,0};for(int n=0;n<3;n++)if(n!=m){int q=pl(m<n?m:n,m<n?n:m);double g=b*G[v][q];int x=v^1<<m,y=v^1<<n;Q t=mul(mul(U[x][n],inv(U[y][m])),inv(U[v][n]));A.a+=g*t.a;A.b+=g*t.b;A.c+=g*t.c;A.d+=g*t.d;
        int d=y,h=d^1<<m;g=b*G[d][q];t=mul(mul(inv(U[h][n]),inv(U[d][m])),U[d][n]);A.a+=g*t.a;A.b+=g*t.b;A.c+=g*t.c;A.d+=g*t.d;}
      U[v][m]=bath(A);if((it&511)==0){Q*u=&U[v][m];double z=1/sqrt(u->a*u->a+u->b*u->b+u->c*u->c+u->d*u->d);u->a*=z;u->b*=z;u->c*=z;u->d*=z;}}
    if(it<0)continue;
    int o=(int)(8*rnd());for(int k=0;k<6;k++){const int*P=PM[k];int X=1<<P[0],Y=1<<P[1],Z=1<<P[2],x=P[0],y=P[1],z=P[2];
#define L_(s,d) mul(U[s][d],U[(s)^(1<<d)][d])
#define PL(s,d,e) mul(mul(U[s][d],U[(s)^(1<<d)][e]),inv(mul(U[s][e],U[(s)^(1<<e)][d])))
      Q a=L_(o,x),bb=L_(o^Y,x);double l0=tr(a),l1=tr(bb),m0=tr(L_(o^Z,x)),m1=tr(L_(o^Y^Z,x));Q ay=L_(o,y);double ly=tr(ay),lyf=tr(L_(o^Z,y));(void)ly;
      double p=tr(PL(o,x,y)),pb=tr(PL(o^X^Y,x,y)),pz=tr(PL(o^Z,x,y)),pzb=tr(PL(o^Z^X^Y,x,y));
      double t=tr(mul(mul(U[o][x],U[o^X][y]),mul(U[o^X^Y][x],inv(U[o][y])))),tz=tr(mul(mul(U[o^Z][x],U[o^X^Z][y]),mul(U[o^X^Y^Z][x],inv(U[o^Z][y]))));
      double st=tr(mul(mul(U[o][x],U[o^X][y]),mul(U[o^X^Y][x],U[o^Y][y])));          /* staircase: flux (1,1), length 4 */
      double be=tr(mul(mul(mul(U[o][x],U[o^X][y]),inv(U[o^Y][x])),mul(mul(U[o^Y][z],inv(U[o^Z][y])),inv(U[o][z]))));
      double co=tr(mul(mul(mul(U[o][x],U[o^X][y]),U[o^X^Y][z]),inv(mul(mul(U[o][z],U[o^Z][y]),U[o^Y^Z][x]))));
      Q h=U[o][y],h2=mul(mul(h,bb),inv(h));double jo=4*q3*(a.b*h2.b+a.c*h2.c+a.d*h2.d),pq=tr(PL(o^X,x,y)),fu=2*q3*(l0*t-.5*pq),dt=4*(a.b*ay.b+a.c*ay.c+a.d*ay.d),rc=l0*l0*tr(ay)*tr(ay)+dt*dt/3;
      double X0=l0*l0-1,X1=l1*l1-1,XZ=m0*m0-1;
      double f[F]={p,p*p,p*pb,p*pzb,l0*l0,l0*l1,l0*m1,X0,l0*t,m0*t,l0*l0*l1*l1,l0*l1*m0*m1,l0*l0*m1*m1,l0*l0*l1*m0,l0*l0*l1*m1,X0*X0,X0*X1,X0*XZ,X0*l0*l1,l0*l1*XZ,X0*l0*m1,X1*l0*m1,rc,be,co,jo,fu,t*t,st*st,t*tz};
      (void)pz;(void)lyf;cn[k][o]++;for(int i=0;i<F;i++)B[k][o][i]+=f[i];}
    if((it+1)%BL==0)for(int k=0;k<6;k++)for(int s=0;s<8;s++)if(cn[k][s]){for(int i=0;i<F;i++){double m=B[k][s][i]/cn[k][s];T1[k][s][i]+=m;T2[k][s][i]+=m*m;B[k][s][i]=0;}nn[k][s]++;cn[k][s]=0;}}
  for(int k=0;k<6;k++)for(int i=0;i<F;i++){double M=0,E=0;for(int s=0;s<8;s++){double m=T1[k][s][i]/nn[k][s];M+=fabs(m)/8;E+=(T2[k][s][i]/nn[k][s]-m*m)/(nn[k][s]-1);}printf("%d %d %s %.6f %.6f\n",tw,k,nm[i],M,sqrt(E)/8);}
  return 0;}
