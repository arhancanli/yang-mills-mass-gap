/* independent check of P(T;b): heat bath + overrelaxation, integration in b by 12-point Gauss-Legendre.
   usage: hb_check T b sec ; build: cc -O3 -o hb_check hb_check.c -lm */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>
static double U(void){return (random()+0.5)/2147483648.0;}
static double cpu(void){return clock()/(double)CLOCKS_PER_SEC;}
static double s[4096][4];
static void unit4(double*v){double n=0;for(int k=0;k<4;k++){v[k]=sqrt(-2*log(U()))*cos(2*M_PI*U());n+=v[k]*v[k];}n=1/sqrt(n);for(int k=0;k<4;k++)v[k]*=n;}
static double en(int A,int B){double e=0;for(int t=0;t<A;t++)for(int x=0;x<B;x++)for(int k=0;k<4;k++)e+=s[t*B+x][k]*(s[t*B+(x+1)%B][k]+s[((t+1)%A)*B+x][k]);return e;}
static void sw(int A,int B,double b,int hb){for(int t=0;t<A;t++)for(int x=0;x<B;x++){double h[4],n=0,*p=s[t*B+x];
  for(int k=0;k<4;k++){h[k]=s[t*B+(x+1)%B][k]+s[t*B+(x+B-1)%B][k]+s[((t+1)%A)*B+x][k]+s[((t+A-1)%A)*B+x][k];n+=h[k]*h[k];}
  n=sqrt(n);for(int k=0;k<4;k++)h[k]/=n;
  if(!hb){double d=0;for(int k=0;k<4;k++)d+=p[k]*h[k];for(int k=0;k<4;k++)p[k]=2*d*h[k]-p[k];continue;}
  double a=b*n,c;/* density sqrt(1-c^2) e^{a c} on [-1,1] */
  do{c=1+log(exp(-2*a)+(1-exp(-2*a))*U())/a;}while(U()>sqrt(1-c*c));
  double v[4],d=0,m=0;unit4(v);for(int k=0;k<4;k++)d+=v[k]*h[k];for(int k=0;k<4;k++){v[k]-=d*h[k];m+=v[k]*v[k];}m=sqrt((1-c*c)/m);for(int k=0;k<4;k++)p[k]=c*h[k]+m*v[k];}}
int main(int c,char**v){int T=atoi(v[1]);double b=atof(v[2]),sec=atof(v[3]);srandom(4242+T);
 double x[6]={.125233408511469,.367831498998180,.587317954286617,.769902674194305,.904117256370475,.981560634246719},w[6]={.249147045813403,.233492536538355,.203167426723066,.160078328543346,.106939325995318,.047175336386512};
 double P=0,E=0;for(int i=0;i<12;i++){double q=i<6?x[i]:-x[i-6],ww=w[i%6]*b/2,B=b*(1+q)/2,r[2],e2=0;
  for(int g=0;g<2;g++){int A=g?2*T:T,X=2*T;for(int j=0;j<A*X;j++)unit4(s[j]);double t0=cpu(),bu=sec/24;while(cpu()-t0<0.1*bu){sw(A,X,B,1);sw(A,X,B,0);}
   double M=0,D=0,Q[20];for(int k=0;k<20;k++){double a=0;long n=0;do{sw(A,X,B,1);sw(A,X,B,0);a+=en(A,X);n++;}while(cpu()-t0<bu*(0.1+0.9*(k+1)/20));Q[k]=a/n;M+=Q[k]/20;}
   for(int k=0;k<20;k++)D+=(Q[k]-M)*(Q[k]-M);r[g]=M;e2+=(g?1:4)*D/20/19;}
  P+=ww*(2*r[0]-r[1]);E+=ww*ww*e2;}
 printf("HB T=%d b=%.3f P=%.4f err=%.4f\n",T,b,P,sqrt(E));}
