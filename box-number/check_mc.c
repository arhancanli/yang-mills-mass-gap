/* 4D SU(2) Wilson theory, weight exp(b sum_p tr U_p/2): mean plaquette u on boxes, heat bath (Kennedy-Pendleton).
   Prints u and binned error. Floating point, statistical errors, NOT a proof. cc -O3 -o mc check_mc.c -lm ; mc 2.4 2 ; mc 6 4 ; mc 5 9 (CPU seconds, mode) */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
#include <time.h>
typedef struct{double a,b,c,d;} Q;
static uint64_t s[4]; static inline uint64_t rl(uint64_t x,int k){return (x<<k)|(x>>(64-k));}
static inline double U(void){uint64_t r=rl(s[1]*5,7)*9,t=s[1]<<17;s[2]^=s[0];s[3]^=s[1];s[1]^=s[2];s[0]^=s[3];s[2]^=t;s[3]=rl(s[3],45);return ((r>>11)+0.5)*0x1.0p-53;}
static inline Q mul(Q x,Q y){Q z={x.a*y.a-x.b*y.b-x.c*y.c-x.d*y.d,x.a*y.b+x.b*y.a+x.c*y.d-x.d*y.c,x.a*y.c-x.b*y.d+x.c*y.a+x.d*y.b,x.a*y.d+x.b*y.c-x.c*y.b+x.d*y.a};return z;}
static inline Q dg(Q x){Q z={x.a,-x.b,-x.c,-x.d};return z;}
static int L[4],V; static int *up,*dn; static Q *u; static int planted=0;
static void setup(int*l){V=1;for(int i=0;i<4;i++){L[i]=l[i];V*=l[i];}up=malloc(4*V*sizeof(int));dn=malloc(4*V*sizeof(int));u=malloc(4*V*sizeof(Q));
 for(int x=0;x<V;x++){int c[4],y=x;for(int i=0;i<4;i++){c[i]=y%L[i];y/=L[i];}int st=1;for(int i=0;i<4;i++){up[4*x+i]=x+((c[i]+1)%L[i]-c[i])*st;dn[4*x+i]=x+((c[i]+L[i]-1)%L[i]-c[i])*st;st*=L[i];}
  for(int i=0;i<4;i++){Q o={1,0,0,0};u[4*x+i]=o;}}}
static void sweep(double b){for(int x=0;x<V;x++)for(int m=0;m<4;m++){Q S={0,0,0,0};int xm=up[4*x+m];
  for(int n=0;n<4;n++)if(n!=m){int xn=up[4*x+n],y=dn[4*x+n];Q t=mul(mul(u[4*xm+n],dg(u[4*xn+m])),dg(u[4*x+n]));
   Q w=mul(mul(dg(u[4*up[4*y+m]+n]),dg(u[4*y+m])),u[4*y+n]);S.a+=t.a+w.a;S.b+=t.b+w.b;S.c+=t.c+w.c;S.d+=t.d+w.d;}
  double k=sqrt(S.a*S.a+S.b*S.b+S.c*S.c+S.d*S.d),B=b*k,a0;
  if(k<1e-12){k=1;B=1e-9;}
  if(B>1.5){for(;;){double c=cos(2*M_PI*U());double dl=-(log(U())+c*c*log(U()))/B;double r=U();if(planted||r*r<=1-0.5*dl){a0=1-dl;if(a0>-1)break;}}}
  else{for(;;){a0=2*U()-1;if(U()<sqrt(1-a0*a0)*exp(B*(a0-1)))break;}}
  double r=sqrt(fmax(0,1-a0*a0)),c=2*U()-1,f=2*M_PI*U(),q=sqrt(1-c*c);Q g={a0,r*q*cos(f),r*q*sin(f),r*c};Q v={S.a/k,-S.b/k,-S.c/k,-S.d/k};u[4*x+m]=mul(g,v);}}
static double plaq(void){double t=0;for(int x=0;x<V;x++)for(int m=0;m<4;m++)for(int n=m+1;n<4;n++){Q p=mul(mul(u[4*x+m],u[4*up[4*x+m]+n]),mul(dg(u[4*up[4*x+n]+m]),dg(u[4*x+n])));t+=p.a;}return t/(6*V);}
static void run(int*l,double b,double sec,double*mean,double*err){setup(l);clock_t t0=clock();for(int i=0;i<300;i++)sweep(b);
 static double z[4000000];int n=0;do{sweep(b);z[n++]=plaq();}while((double)(clock()-t0)/CLOCKS_PER_SEC<sec&&n<4000000);
 int nb=40,m=n/nb;double M=0,E=0,bm[40];for(int i=0;i<nb;i++){bm[i]=0;for(int j=0;j<m;j++)bm[i]+=z[i*m+j];bm[i]/=m;M+=bm[i]/nb;}for(int i=0;i<nb;i++)E+=(bm[i]-M)*(bm[i]-M);*mean=M;*err=sqrt(E/nb/(nb-1));free(up);free(dn);free(u);}
int main(int c,char**v){double sec=atof(v[1]);int mode=atoi(v[2]);s[0]=1234567+mode;s[1]=987654321;s[2]=5555;s[3]=424242;for(int i=0;i<100;i++)U();
 double b2[]={0.5,1.0,1.5,1.9,2.2,2.6,3.2,4,6,10},b4[]={2.0,2.2,2.3,2.4,2.6};
 int n=mode==2?2:4;double*bb=mode==2?b2:b4;int nb=mode==2?10:5;
 if(mode==9){int l[4]={8,8,8,8};double m,e;run(l,2.3,sec,&m,&e);printf("8^4 b=2.3 correct: u=%.5f(%.5f)\n",m,e);planted=1;run(l,2.3,sec,&m,&e);printf("8^4 b=2.3 PLANTED (acceptance step dropped): u=%.5f(%.5f)\n",m,e);return 0;}
 for(int i=0;i<nb;i++){int A[4]={n,n,n,n},B[4]={n,2*n,2*n,2*n},C[4]={2*n,2*n,2*n,2*n};double a,ea,h,eh,t,et;
  run(A,bb[i],sec*0.25,&a,&ea);run(B,bb[i],sec*0.75,&h,&eh);run(C,bb[i],sec*1.5,&t,&et);double f=96.0*n*n*n*n;
  printf("n=%d b=%.2f u(n^4)=%.5f u(n,(2n)^3)=%.5f u((2n)^4)=%.5f  dP/db=%.2f(%.2f) dD/db=%.2f(%.2f)\n",n,bb[i],a,h,t,f*(h-t),f*hypot(eh,et),f*(a-t),f*hypot(ea,et));fflush(stdout);}
 return 0;}
