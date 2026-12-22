/* Referee: the 2 x 2 torus by Haar sampling: every exact 2D integral used in cert2.py, plain and with one twisted plaquette, coupling b and (weight squared) 2b.
   Twisted plaquette: corner (0,0). usage: layer b samples seed ; name, then mean/error for V, V twisted, V^2, V^2 twisted */
#include "su2.h"
#define F 44
static const char*nm[F]={"1","p","pp","pq","LL","X","p_LL","p_X","XLL","XX","a","Lt","a_p","Lt_p1","Lt_p3","aa","Xa","X0X1","L3L1","LLX1","a_pp","a_pq1","a_pq2","tt","tt_a","tt_LL","tt_b","tt_YY","stst","st_a","st_LL","cross","rho","crossA","tt_p1","tt_p3","ttLL","L4","tt4","st4","rho2","jo","fu","jo2"};
int main(int c,char**w){(void)c;double b=atof(w[1]);long N=atol(w[2]);seed(atol(w[3]));double lc=lc0(b),q3=1/sqrt(3.);static double A[4][F],B[4][F];
  for(long it=0;it<N;it++){Q U[4][2];for(int v=0;v<4;v++)for(int m=0;m<2;m++)U[v][m]=haar();double P[4],e=0;for(int v=0;v<4;v++){P[v]=tr(mul(mul(U[v][0],U[v^1][1]),inv(mul(U[v][1],U[v^2][0]))));e+=P[v]/2;}
    Q a=mul(U[0][0],U[1][0]),d=mul(U[2][0],U[3][0]),y0=mul(U[0][1],U[2][1]),y1=mul(U[1][1],U[3][1]);double l0=tr(a),l1=tr(d),k0=tr(y0),k1=tr(y1);
    /* deformed string: x-link (0,0), up at x=1 by link (1,0)y, x-link (1,1), down at x=0 by link (0,0)y; with L_0 it encloses the plaquette with corner (1,0) = index 1 */
    double t=tr(mul(mul(U[0][0],U[1][1]),mul(U[3][0],inv(U[0][1])))),st=tr(mul(mul(U[0][0],U[1][1]),mul(U[3][0],U[2][1])));
    double X0=l0*l0-1,X1=l1*l1-1,p=P[3],q=P[1],r=P[2],dt=4*(a.b*y0.b+a.c*y0.c+a.d*y0.d),rho=l0*l0*k0*k0+dt*dt/3;Q h=U[0][1],h2=mul(mul(h,d),inv(h));double jo=4*q3*(a.b*h2.b+a.c*h2.c+a.d*h2.d),fu=2*q3*(l0*t-.5*q);
    double f[F]={1,p,p*p,p*q,l0*l0,X0,p*l0*l0,p*X0,l0*l0*X0,X0*X0,l0*l1,l0*t,l0*l1*p,l0*t*q,l0*t*p,l0*l0*l1*l1,X0*l0*l1,X0*X1,l0*l0*l0*l1,l0*l0*X1,l0*l1*p*p,l0*l1*p*r,l0*l1*p*q,t*t,t*t*l0*l1,t*t*l0*l0,t*t*k0*k1,t*t*k0*k0,st*st,st*st*l0*l1,st*st*l0*l0,l0*l0*k0*k0,rho,l0*l0*k0*k1,t*t*q,t*t*p,t*t*l0*l0,l0*l0*l0*l0,t*t*t*t,st*st*st*st,rho*rho,jo,fu,jo*jo};
    double W[4]={exp(b*e-4*lc),exp(b*(e-P[0])-4*lc)};W[2]=W[0]*W[0];W[3]=W[1]*W[1];for(int k=0;k<4;k++)for(int i=0;i<F;i++){double z=W[k]*f[i];A[k][i]+=z;B[k][i]+=z*z;}}
  for(int i=0;i<F;i++){printf("%s",nm[i]);for(int k=0;k<4;k++){double m=A[k][i]/N;printf(" %.6f %.6f",m,sqrt((B[k][i]/N-m*m)/N));}printf("\n");}return 0;}
